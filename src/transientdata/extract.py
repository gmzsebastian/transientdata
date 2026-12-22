"""Extract time series from configured local publications.

    from transientdata import extract
    path = extract.main(bibcode, project=project)
    paths = extract.main(project=project)       # all papers, or pass a list

Inputs are local publication files and validated settings. No network access or
execution of publication code.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import tempfile
import warnings
from collections import Counter
from datetime import UTC, date, datetime
from decimal import Decimal as D
from pathlib import Path

from .metadata import infer

EPOCH = date(1858, 11, 17)
# Largest difference in days from the time at the observatory. Light takes up to 499 s from the Sun
# to the Earth. A barycentric date may also be on the TDB scale, 69 s ahead of UTC.
TIME_FRAMES = {"HJD": ("heliocentric", "0.006"), "BJD": ("barycentric", "0.007")}
FRONT = [
    "row_id",
    "paper_id",
    "bibcode",
    "status",
    "selected",
    "selection_reason",
    "warning",
    "duplicate_review",
    "selected_row_id",
    "mjd",
    "telescope",
    "instrument",
    "band_id",
    "mag",
    "mag_err",
    "mag_sys",
    "flux",
    "flux_err",
    "flux_unit",
    "det_flag",
    "epoch_class",
    "early_limit",
    "unknown_filter",
    "facility_note",
    "src_file",
    "src_row",
    "src_col",
    "src_locator",
    "dataset_id",
    "time_pub",
    "filter_pub",
    "facility_pub",
    "mag_pub",
    "mag_err_pub",
    "flux_pub",
    "flux_err_pub",
    "flux_unit_pub",
    "mag_err_adopted",
    "mjd_err",
    "obs_id_pub",
    "source_sha256",
    "source_flag",
    "row_note",
]


def number(s):
    """Strict finite number, preserving the source precision separately."""
    v = s.lstrip("<>~").replace("−", "-")
    if not D(v).is_finite():
        raise ValueError(f"Non-finite measurement {s!r}")
    return v


def step(s):
    return D(1).scaleb(D(s).as_tuple().exponent)


def decimal_string(v):
    return format(v.normalize(), "f")


def microjy(s, unit):
    if not s:
        return ""
    raw = number(s)
    if unit == "uJy":
        return raw
    return decimal_string(D(raw) * {"Jy": 1000000, "mJy": 1000}[unit])


def timestamp(s, kind):
    if kind == "undated":
        return "", "none", "", "na"
    if kind == "MJD":
        return s, "published", format(step(s), "f"), "printed_decimals"
    if kind == "JD":
        return str(D(s) - D("2400000.5")), "published", format(step(s), "f"), "printed_decimals"
    if kind in {"HJD", "BJD"}:
        # No light-travel correction. That needs the target coordinates. See TIME_FRAMES.
        if D(s) < D("2400000.5"):
            raise ValueError(f"{kind} value {s!r} looks shifted. Supply full Julian dates")
        return str(D(s) - D("2400000.5")), "published", format(step(s), "f"), "printed_decimals"
    if kind == "UT_decimal_day":
        day, frac = s.split(".")
        v = (date.fromisoformat(day.replace("/", "-")) - EPOCH).days
        return f"{v}.{frac}", "computed_from_date", format(step("0." + frac), "f"), "printed_decimals"
    if kind == "UT_date":
        return str((date.fromisoformat(s) - EPOCH).days) + ".5", "computed_from_date", "1", "inferred"
    if kind == "UT_datetime":
        if ":" in s:
            dt = datetime.fromisoformat(s)
            if dt.tzinfo is not None:
                dt = dt.astimezone(UTC)
            seconds = D(dt.hour * 3600 + dt.minute * 60 + dt.second) + D(dt.microsecond) / 1_000_000
            v = (dt.date() - EPOCH).days + seconds / 86400
            if dt.microsecond:
                return f"{v:.11f}", "computed_from_date", "0.00000000001", "printed_decimals"
            return f"{v:.5f}", "computed_from_date", "0.00001", "printed_decimals"
        y, m, d = s.split()
        month = [
            "Jan",
            "Feb",
            "Mar",
            "Apr",
            "May",
            "Jun",
            "Jul",
            "Aug",
            "Sep",
            "Oct",
            "Nov",
            "Dec",
        ].index(m[:3]) + 1
        v = (date(int(y), month, int(d)) - EPOCH).days
        return f"{v}.5", "computed_from_date", "1", "inferred"
    if kind == "phase":  # caller supplies MJD from the paper's epoch and redshift
        return "", "computed_from_phase", format(step(s), "f"), "printed_decimals"
    raise ValueError(kind)


def observed(r):
    """Reconstruct apparent magnitudes only with sufficient correction metadata."""
    if not r["mag"]:
        return "", "na"
    flags = (r["mw_ext"], r["host_ext"], r["distmod_applied"])
    if flags == ("no", "no", "no"):
        return r["mag"], "as_published"
    if set(flags) & {"unknown", "conflicted"}:
        return ("", "not_restorable") if "yes" in flags else (r["mag"], "uncertain")
    need = "+".join(x for x, v in zip(("mw", "host"), flags[:2], strict=True) if v == "yes")
    ext = dict(x.split("=") for x in r.get("ext_per_band", "").split(";") if x)
    if need and (need != r.get("ext_per_band_scope") or r["filter_pub"] not in ext):
        return "", "not_restorable"
    if flags[2] == "yes" and not r.get("distmod"):
        return "", "not_restorable"
    value = D(r["mag"]) + (D(ext[r["filter_pub"]]) if need else 0)
    if flags[2] == "yes":
        value += D(r["distmod"])
    return str(value), "restored"


class Paper:
    def __init__(self, code, project):
        self.project = project
        self.folder = project.sources / code
        if self.folder.is_symlink() or self.folder.resolve().parent != project.sources:
            raise ValueError("Paper inputs must be local to this project")
        profile = project.papers[code]
        self.meta = {
            "bibcode": code,
            "title": profile.get("title", ""),
            "doi": profile.get("doi", ""),
            "arxiv_id": profile.get("arxiv_id", ""),
            "version": str(profile.get("version", "")),
        }
        metadata = self.folder / "metadata.json"
        if metadata.is_symlink():
            raise ValueError("Metadata must be local to the publication")
        if metadata.is_file():
            downloaded = json.loads(metadata.read_text(encoding="utf8"))
            if downloaded.get("bibcode") != code or any(
                self.meta[k] and self.meta[k] != str(downloaded.get(k, ""))
                for k in ("arxiv_id", "version")
            ):
                raise ValueError(f"Metadata does not match the pinned edition of {code}")
            self.meta.update(downloaded)
        self.a = self.meta["arxiv_id"]
        self.id = code + "_" + profile.get("label", code)
        self.series = {}
        self.count = Counter()
        self.rows = []
        self.cache = {}
        self.hashes = {}
        manifest = self.folder / "manifest.json"
        if manifest.is_symlink():
            raise ValueError("Manifest must be local to the publication")
        record = json.loads(manifest.read_text(encoding="utf8")) if manifest.exists() else {}
        assets = record.get("assets", {})
        self.expected = {
            name: digest for asset in assets.values() for name, digest in asset["files"].items()
        }
        self.expected.update(record.get("derivatives", {}))
        if record and record.get("bibcode", code) != code:
            raise ValueError(f"Manifest belongs to a different publication than {code}")
        self.changed = set()

    def data(self, name):
        if name not in self.cache:
            path = (self.folder / name).resolve()
            if not path.is_relative_to(self.folder.resolve()):
                raise ValueError(name)
            data = path.read_bytes()
            self.hashes[name] = hashlib.sha256(data).hexdigest()
            if self.expected and self.expected.get(name) != self.hashes[name]:
                self.changed.add(name)
                warnings.warn(
                    f"{self.id}: {name} differs from the current download manifest", stacklevel=2
                )
            self.cache[name] = data
        return self.cache[name]

    def add(
        self,
        key,
        n,
        col,
        t,
        f,
        mag="",
        err="",
        *,
        passband,
        flux="",
        ferr="",
        tel="",
        limit=False,
        **kw,
    ):
        """Record the measurement and its location in the publication."""
        r = self.series[key].copy()
        band, fid, pc, wave = passband
        self.count[key] += 1
        ds = self.id + "__" + key
        rid = f"{ds}__{n:05d}"
        mjd, origin, tq, basis = timestamp(t, r["time_pub_type"])
        det = (
            "upper_limit"
            if limit or mag.startswith(">") or flux.startswith("<")
            else ("detection" if mag else "measurement")
        )
        me = number(err) if err and err.lower() != "nan" and det == "detection" else ""
        unit = r["flux_unit_pub"]
        r.update(
            row_id=rid,
            dataset_id=ds,
            paper_id=self.id,
            arxiv_id=self.a,
            arxiv_version=str(self.meta["version"]),
            bibcode=self.meta["bibcode"],
            doi=self.meta.get("doi", ""),
            title=self.meta["title"],
            src_row=str(n),
            src_col=col,
            time_pub=t,
            mjd=mjd,
            mjd_origin=origin,
            time_quant=tq,
            time_quant_basis=basis,
            mjd_err_type="na",
            mjd_err="",
            filter_pub=f,
            filter_id=fid,
            band_id=band,
            passband_class=pc,
            lambda_eff_A=wave,
            facility_pub=tel,
            det_flag=det,
            mag_pub=mag,
            mag_err_pub=err,
            mag=number(mag) if mag else "",
            mag_err=me,
            flux_pub=flux,
            flux_err_pub=ferr,
            flux_unit="uJy" if flux else "na",
            flux=microjy(flux, unit),
            flux_err=microjy(ferr, unit),
            is_digitized="no",
            obs_id_pub="",
            source_flag="",
            row_note="",
            _parent=None,
            _issues=set(),
            _reject="",
        )
        r.update(kw)
        r["source_sha256"] = self.hashes[r["src_file"]]
        if r["src_file"] in self.changed:
            r["_issues"].add("Source differs from download manifest")
        r["is_synthetic"] = "yes" if r["phot_method"] == "synthetic" else "no"
        r["err_zero_flag"] = "yes" if any(v and D(v) == 0 for v in (me, r["flux_err"])) else "no"
        if r["mjd_err"] and r["mjd_err_type"] == "na":
            r["mjd_err_type"] = "half_range"
        r["epoch_class"] = (
            "at_or_after_reference"
            if r["mjd"] and D(r["mjd"]) >= self.project.t0
            else "before_reference"
        )
        if not r["mjd"] and not r.get("mjd_null_reason"):
            raise ValueError(f"{rid}: no epoch or reason")
        r["mag_obs"], r["mag_obs_status"] = observed(r)
        r.update(self.project.identity)
        r.update(source_telescope=r["telescope"], source_instrument=r["instrument"])
        self.rows.append(r)
        return r


def link(x, y, reason):
    x["_parent"], x["_reject"] = y, reason


def eligible(r):
    return not r["_reject"] and r["_parent"] is None


def finalize(r):
    owner = r
    visited = set()
    while owner["_parent"] is not None:
        if owner["row_id"] in visited:
            raise ValueError(f"Cycle in links for {r['row_id']}")
        visited.add(owner["row_id"])
        owner = owner["_parent"]
    keep = eligible(r)
    r["selected"] = "yes" if keep else "no"
    r["selected_row_id"] = owner["row_id"] if eligible(owner) else ""
    r["linked_row_id"] = r["_parent"]["row_id"] if r["_parent"] else ""
    r["selection_delta_mag"] = ""
    if not keep and eligible(owner) and r["mag"] and owner["mag"]:
        r["selection_delta_mag"] = f"{D(r['mag']) - D(owner['mag']):.7f}"
    r["selection_reason"] = r["_reject"] or (
        "Early limit" if r["early_limit"] == "yes" else "Numerical photometry"
    )
    infer(r)
    finish_metadata(r)
    issues = r["_issues"]
    if r["unknown_filter"] == "yes":
        issues.add("Unknown passband")
    if r["err_zero_flag"] == "yes":
        issues.add("Printed zero error")
    if r.get("mag_err_adopted"):
        issues.add("Adopted error")
    if r["early_limit"] == "yes":
        issues.add("Early limit")
    if r["det_flag"] == "measurement" and not r["flux_err"]:
        issues.add("No flux uncertainty")
    if r["det_flag"] == "detection" and not (r["mag_err"] or r.get("mag_err_adopted")):
        issues.add("No magnitude uncertainty")
    if r["is_synthetic"] == "yes":
        issues.add("Spectrum-derived")
    if r["source_flag"].startswith("0x") and int(r["source_flag"], 16):
        issues.add("Source mask " + r["source_flag"])
    if r["system_inference"] and r["magsys_basis"] != "configured":
        issues.add("Check magnitude system")
    if r["mag_sys"] == "unknown" and r["mag"]:
        issues.add("Unknown magnitude system")
    if r["row_note"]:
        issues.add(r["row_note"])
    if not r["row_note"]:
        notes = []
        if r["filter_basis"].startswith("inferred"):
            notes.append(
                "Candidate passband mapping from "
                + r["filter_basis"].removeprefix("inferred_from_").replace("_", " ")
            )
        if r["mag_obs_status"] == "not_restorable":
            notes.append("Insufficient information to reconstruct the observed magnitude")
        if r["mjd_origin"] == "computed_from_date" and r["mjd_err"] == "0.5":
            notes.append("Calendar date represented by noon")
        if r["facility_note"]:
            notes.append(r["facility_note"])
        r["row_note"] = ". ".join(notes)
    r["warning"] = " | ".join(sorted(issues))
    r["status"] = ("warning" if issues else "included") if keep else "excluded"


# Provenance grades describe the evidence for each group of fields.
GROUP_KEYS = {
    "facility": ["source_telescope"],
    "status": ["data_status"],
    "filter": [],
    "magsys": ["mag_sys"],
    "calib": ["calib_ref"],
    "time": ["time_ref", "time_scale", "time_frame"],
    "method": ["phot_method", "image_product"],
    "hostsub": ["host_sub", "host_sub_method"],
    "mwext": ["mw_ext"],
    "hostext": ["host_ext"],
    "kcorr": ["k_corr", "s_corr"],
    "distmod": ["distmod_applied"],
    "limit": ["limit_method"],
    "err": ["err_type"],
    "sat": ["saturated"],
    "exptime": [],
}
GRADE = {
    "configured": "B",
    "stated_in_table": "A",
    "stated_in_text": "A",
    "inferred_from_context": "B",
    "inferred_from_instrument_default": "C",
    "unknown": "U",
}


def grades_for(r):
    grades = {g: GRADE[r[g + "_basis"]] for g in GROUP_KEYS}
    r["conf_min"] = max(
        (grades[g] for g in ("filter", "magsys", "hostsub", "mwext", "hostext")), key="ABCU".index
    )
    r["conf_low_fields"] = ";".join(g for g in GROUP_KEYS if grades[g] != "A")
    r["groups_incomplete"] = ";".join(
        g
        for g, keys in GROUP_KEYS.items()
        if grades[g] != "U" and any(r.get(k) == "unknown" for k in keys)
    )


def finish_metadata(r):
    grades_for(r)
    r["schema_version"] = "v1.2"
    r["measurement_id"] = r["linked_row_id"] or r["row_id"]


def columns(project):
    """Use the same schema for individual publications and a full batch."""
    fields = {
        "arxiv_id",
        "arxiv_version",
        "doi",
        "title",
        "source_instrument",
        "source_telescope",
        "time_quant",
        "time_quant_basis",
        "mjd_origin",
        "mjd_err_type",
        "mjd_null_reason",
        "filter_id",
        "passband_class",
        "lambda_eff_A",
        "mag_obs",
        "mag_obs_status",
        "err_zero_flag",
        "is_digitized",
        "is_synthetic",
        "selection_delta_mag",
        "linked_row_id",
        "measurement_id",
        "schema_version",
        "conf_min",
        "conf_low_fields",
        "groups_incomplete",
        "wavelength_basis",
        "system_inference",
        "system_pub",
        "observer",
        "observer_pub",
        "phase_pub",
        "redshift",
        "time_zero_mjd",
        "phase_frame",
        "time_pub_type",
        "time_ref",
        "time_scale",
        "time_frame",
        "data_status",
        "phot_method",
        "host_sub",
        "mw_ext",
        "host_ext",
        "distmod_applied",
        "distmod",
        "ext_per_band",
        "ext_per_band_scope",
        "extinction_evidence",
        "mw_ebv",
        "host_ebv",
        "ext_rv",
        "ext_law",
        "limit_sigma",
        "saturated",
    }
    fields.update(key + "_basis" for key in GROUP_KEYS)
    fields.update(project.identity)
    return FRONT + sorted(fields - set(FRONT))


def compile_papers(bibcode=None, *, project):
    """Return measurements keyed by publication ID."""
    from .tables import read_tables

    requested = (
        list(project.papers)
        if bibcode is None
        else ([bibcode] if isinstance(bibcode, str) else list(dict.fromkeys(bibcode)))
    )
    if not requested or any(code not in project.papers for code in requested):
        raise ValueError(f"Expected one or more of the configured ADS bibcodes. Received {requested}")
    project.paths()
    result = {}
    for code in requested:
        records = read_tables(Paper(code, project))
        for r in records:
            finalize(r)
        if len({r["row_id"] for r in records}) != len(records):
            raise ValueError(f"Duplicate row IDs for {code}")
        result[code] = [{k: v for k, v in r.items() if not k.startswith("_")} for r in records]
        result[code].sort(key=lambda r: (D(r["mjd"] or "Infinity"), r["row_id"]))
    return result


def write_csv(path, fields, records, project):
    """Replace a file only after the full CSV was written successfully."""
    if path.parent.is_symlink() or path.parent.resolve() not in (project.workdir, project.output):
        raise ValueError("Output directory must be inside the project")
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", encoding="utf8", newline="", dir=path.parent, delete=False, suffix=".tmp"
    ) as f:
        tmp = Path(f.name)
        try:
            writer = csv.DictWriter(f, fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)
            f.close()
            os.replace(tmp, path)
        finally:
            tmp.unlink(missing_ok=True)


def report_rows(code, records, report):
    selected = [r for r in records if r["selected"] == "yes"]
    excluded = Counter(r["selection_reason"] for r in records if r["selected"] == "no")
    issues = Counter(issue for r in selected for issue in r["warning"].split(" | ") if issue)
    kinds = Counter(r["det_flag"] for r in selected)
    filters = Counter(r["filter_id"] for r in selected)
    report(
        f"  {code} | {len(records):,} rows, {len(selected):,} selected, "
        f"{len(records) - len(selected):,} rejected, {sum(bool(r['warning']) for r in selected):,} "
        "selected with warnings"
    )
    if selected:
        report(
            f"    MJD {selected[0]['mjd']} to {selected[-1]['mjd']} | "
            f"{kinds['detection']:,} magnitudes, {kinds['measurement']:,} fluxes, "
            f"{kinds['upper_limit']:,} upper limits"
        )
        report("    Filters | " + ", ".join(f"{band} ({n})" for band, n in filters.most_common()))
    for reason, count in excluded.most_common():
        report(f"    Rejected {count:,} | {reason}")
    for issue, count in issues.most_common():
        report(f"    Warning on {count:,} | {issue}")


def main(bibcode=None, *, project, report=print):
    """Write one, several or all paper CSVs. Only requested outputs change."""
    result = {}
    fields = columns(project)
    for code, records in compile_papers(bibcode, project=project).items():
        path = project.output / (code + ".csv")
        write_csv(path, fields, records, project)
        report_rows(code, records, report)
        result[code] = path
    return result[bibcode] if isinstance(bibcode, str) else result


def combined(*, project):
    """Yield the curated light curve in time order from the saved outputs."""
    selected = []
    for code in project.papers:
        with (project.output / (code + ".csv")).open(encoding="utf8", newline="") as f:
            for row in csv.DictReader(f):
                project.verify(row)
                if row["selected"] == "yes":
                    selected.append(row)
    yield from sorted(selected, key=lambda r: (D(r["mjd"]), r["row_id"]))
