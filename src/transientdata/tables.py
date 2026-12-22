"""Discover common photometry layouts or read explicit publication mappings."""

from __future__ import annotations

import csv
import hashlib
import io
import re
import warnings
from collections import Counter
from decimal import Decimal, InvalidOperation
from pathlib import Path

from . import extinction, space
from .download import TEXT_TABLES, parse_mrt, safe_name, text_of
from .extract import GROUP_KEYS, TIME_FRAMES, Paper, columns, decimal_string, link, number, timestamp
from .metadata import CAMERA_NOTE, SYSTEM_NOTE, SYSTEMS, TITLE_NOTE, passband
from .project import OLD_EPOCH, object_key, project_from_mapping

# A flux is a detection from this ratio of flux to error. A weaker one never sets phase zero.
DETECTION_SIGMA = 3
BY_USER = "stated by the user"

ROLES = {
    "object",
    "time",
    "filter",
    "mag",
    "mag_err",
    "flux",
    "flux_err",
    "limit",
    "telescope",
    "instrument",
    "system",
    "observation_id",
}
OPTIONS = {
    "auto",
    "system",
    "src_file",
    "format",
    "header",
    "carry_object",
    "columns",
    "single_object",
    "filter",
    "filters",
    "time_type",
    "flux_unit",
    "telescope",
    "instrument",
    "mw_ext",
    "host_ext",
    "extinction_mag",
    "extinction_evidence",
    "time_zero_mjd",
    "redshift",
    "phase_frame",
    "skip_rows",
    "limit_sigma",
    "missing",
    "where",
    "sha256",
    "synthetic",
    "src_locator",
    "caption",
    "set_aside",
    "row_label",
    "title_warning",
    "keep_early_limits",
}


def deluxetable(data, table):
    """One AAS data block, literal cells only. Do not expand or execute TeX."""
    text = re.sub(r"(?m)(?<!\\)%.*$", "", text_of(data))
    blocks = re.findall(r"\\startdata\b(.*?)\\enddata\b", text, flags=re.DOTALL)
    if len(blocks) != 1 or not isinstance(table.get("header"), list):
        raise ValueError("Use one AAS data block and specify header in published column order")
    yield table["header"]
    body = re.sub(r"\\(?:hline|toprule|midrule|bottomrule)\b", "", blocks[0])
    for line in body.split(r"\\"):
        if line.strip():
            yield [v.strip().replace("$", "").replace("~", " ") for v in line.split("&")]


def measurement(values):
    """Split a symmetric error in a single cell, preserving printed precision."""
    key = "mag" if "mag" in values else "flux"
    parts = re.split(r"\s*(?:±|\\pm|\+/-)\s*", values[key])
    if m := re.fullmatch(r"([^()]*[^()\s])\s*\(\s*([^()]*?)\s*\)", values[key]):
        if re.fullmatch(r"\d+", m[2]):
            raise ValueError(
                f"Ambiguous uncertainty in {values[key]!r}. A whole number in parentheses may count "
                "the last printed digits. Write the error out in full, such as 15.02(0.03)"
            )
        if not re.fullmatch(r"\d*\.\d+(?:[eE][+-]?\d+)?", m[2]):
            raise ValueError(f"Cannot read the parentheses in {values[key]!r} as an uncertainty")
        parts = [m[1], m[2]]
    if len(parts) > 2 or (len(parts) == 2 and (not parts[1] or values.get(key + "_err"))):
        raise ValueError(f"Ambiguous measurement or uncertainty {values[key]!r}")
    if len(parts) == 2:
        values[key + "_err"] = parts[1]
    values[key] = re.sub(r"^([<>])\s+", r"\1", parts[0])


def records(data, table):
    """Return data-record numbers, counting other objects too. Skip comment lines before parsing."""
    fmt = table.get("format", Path(table["src_file"]).suffix.lstrip(".").lower())
    if fmt == "tex":
        rows = deluxetable(data, table)
    elif fmt == "mrt":
        rows = iter(parse_mrt(data))
    else:
        lines = (
            line
            for n, line in enumerate(io.StringIO(text_of(data)), 1)
            if n > table.get("skip_rows", 0) and line.strip() and not line.lstrip().startswith("#")
        )
        if fmt == "whitespace":
            rows = (line.split() for line in lines)
        elif fmt in ("csv", "tsv"):
            rows = csv.reader(lines, delimiter="," if fmt == "csv" else "\t", strict=True)
        else:
            raise ValueError(f"Unsupported format {fmt!r}. Specify csv, tsv, whitespace, tex or mrt.")
    if fmt not in ("tex", "mrt") and "header" in table:
        header = table["header"]
    else:
        header = [v.strip() for v in next(rows, ())]
    if not header or not all(header) or len(header) != len(set(header)):
        raise ValueError("Expected unique, nonempty column names")
    needed = set(table["columns"].values()) | set(table.get("where", {}))
    if "row_label" in table:
        needed.add(table["row_label"]["column"])
    missing = needed - set(header)
    if missing:
        raise ValueError(f"Missing columns {sorted(missing)}")
    for n, cells in enumerate(rows, 1):
        if len(cells) != len(header):
            raise ValueError(f"Record {n} has {len(cells)} cells for {len(header)} columns")
        yield n, dict(zip(header, map(str.strip, cells), strict=True))


def cell_values(row, table):
    """Values of one record by role, with the limit flags of automatic tables in one form."""
    missing = table.get("missing", ("", "NA", "NaN", "nan", "--"))
    values = {k: "" if row[v] in missing else row[v] for k, v in table["columns"].items()}
    if table.get("auto"):
        flag = values.get("limit", "").casefold()
        bound = ">" if "mag" in values else "<"
        values["limit"] = {bound: "1", "t": "1", "f": "0", "ul": "1"}.get(flag, flag)
    return values


def upper_limit(values):
    """Whether a measurement is a limit, from its inequality sign or its limit column."""
    sign = values.get("mag", "").startswith(">") or values.get("flux", "").startswith("<")
    flag = values.get("limit", "").casefold()
    if flag not in ("", "0", "1", "true", "false", "yes", "no"):
        raise ValueError(f"Ambiguous limit flag {flag!r}")
    if flag in {"0", "false", "no"} and sign:
        raise ValueError("Limit flag contradicts the published inequality")
    return sign or flag in {"1", "true", "yes"}


def is_detection(values, limit):
    """A magnitude that is not a limit, or a flux of at least DETECTION_SIGMA times its error."""
    if limit or values.get("mag"):
        return not limit
    error = Decimal(number(values.get("flux_err") or "0"))
    return error > 0 and Decimal(number(values["flux"])) >= DETECTION_SIGMA * error


def extinction_basis(table, treatment):
    if treatment == "unknown":
        return "unknown"
    evidence = table.get("extinction_evidence", BY_USER)
    return "configured" if BY_USER in evidence else "stated_in_table"


def definition(project, table):
    cols = table["columns"]
    extra = (table.keys() - OPTIONS) | (cols.keys() - ROLES)
    if extra:
        raise ValueError(f"Unknown settings or column roles {sorted(extra)}")
    if ("object" in cols) == (table.get("single_object") is True):
        raise ValueError("Map the object column or explicitly set single_object=true")
    if table.get("carry_object", False) is not False and (
        table["carry_object"] is not True or "object" not in cols
    ):
        raise ValueError("carry_object requires an object column and a boolean")
    if "time" not in cols or ("filter" in cols) == ("filter" in table):
        raise ValueError("Map time and choose either a filter column or a fixed filter")
    if ("mag" in cols) == ("flux" in cols):
        raise ValueError("Map one independent quantity per series, mag or flux")
    if ("mag_err" in cols and "mag" not in cols) or ("flux_err" in cols and "flux" not in cols):
        raise ValueError("The error and measurement must use the same quantity")
    if "system" in cols and "flux" in cols:
        raise ValueError("Only magnitude measurements use a system column")
    if not isinstance(table.get("synthetic", False), bool):
        raise TypeError("synthetic must be a boolean")
    if "flux" in cols and table.get("flux_unit") not in ("Jy", "mJy", "uJy"):
        raise ValueError("Specify flux_unit in Jy, mJy or uJy")
    time_type = table["time_type"]
    if time_type not in ("MJD", "JD", "HJD", "BJD", "UT_decimal_day", "UT_datetime", "UT_date", "phase"):
        raise ValueError(f"Unknown time_type {time_type}")
    if time_type == "phase":
        if table.get("phase_frame") not in {"observer", "rest"} or "time_zero_mjd" not in table:
            raise ValueError("Specify the publication's time_zero_mjd and phase_frame")
        if table["phase_frame"] == "rest" and "redshift" not in table:
            raise ValueError("Rest-frame phase requires a redshift")
    filters = table.get("filters", project.filters)
    for label, (band, fid, system) in filters.items():
        if (
            not band
            or not isinstance(band, str)
            or fid not in project.registry
            or system not in {"AB", "Vega", "unknown", *(["ST"] if space.pivot(fid) else [])}
        ):
            raise ValueError(f"Check band, registry ID and magnitude system for {label!r}")
    # Assume apparent magnitudes only. Undo previous corrections solely when explicitly quantified.
    mw, host = (table.get(k, "unknown") for k in ("mw_ext", "host_ext"))
    if {mw, host} - {"yes", "no", "unknown"}:
        raise ValueError("Use yes, no or unknown for mw_ext and host_ext")
    scope = "+".join(k for k, flag in (("mw", mw), ("host", host)) if flag == "yes")
    corrections = table.get("extinction_mag", {})
    if corrections and (not scope or "unknown" in (mw, host)):
        raise ValueError("Specify which corrections the published extinction values undo")
    row = dict.fromkeys(columns(project), "")
    row.update({key + "_basis": "unknown" for key in GROUP_KEYS})
    row.update(
        src_file=safe_name(table["src_file"]),
        src_locator=table.get("src_locator", ""),
        time_pub_type=time_type,
        time_basis="stated_in_table",
        time_ref="unknown",
        time_scale="unknown",
        time_frame=TIME_FRAMES.get(time_type, ("observer",))[0],
        phase_frame=table.get("phase_frame", ""),
        time_zero_mjd=str(table.get("time_zero_mjd", "")),
        redshift=str(table.get("redshift", "")),
        filter_basis="stated_in_table",
        flux_unit_pub=table.get("flux_unit", "na"),
        data_status="published",
        phot_method="synthetic" if table.get("synthetic") else "unknown",
        limit_sigma=str(table.get("limit_sigma", "")),
        saturated="unknown",
        host_sub="unknown",
        mw_ext=mw,
        host_ext=host,
        distmod_applied="no",
        mwext_basis=extinction_basis(table, mw),
        hostext_basis=extinction_basis(table, host),
        extinction_evidence=table.get("extinction_evidence", ""),
        ext_per_band_scope=scope,
        ext_per_band=";".join(f"{b}={number(str(v))}" for b, v in corrections.items()),
    )
    return row


def populate(p, key, n, table, values, gaia=False):
    meta = p.series[key]
    band = values.get("filter", table.get("filter"))
    telescope = values.get("telescope") or table.get("telescope", "")
    instrument = values.get("instrument") or table.get("instrument", "")
    auto = table.get("auto", False)
    assumed_camera = False
    if auto:
        info, system, telescope, instrument, assumed_camera = passband(
            band, telescope, instrument, table.get("caption", ""), gaia
        )
    else:
        filters = table.get("filters", p.project.filters)
        if band not in filters:
            raise ValueError(f"No filter mapping for {band!r}")
        label, fid, system = filters[band]
        info = (label, fid, *p.project.registry[fid])
    published = values.get("system") or table.get("system", "")
    if published:
        system = SYSTEMS.get(published.lower().replace(" ", ""))
        if system is None:
            raise ValueError(f"Unsupported magnitude system {published!r}")
        if system == "ST" and not space.pivot(info[1]):
            raise ValueError(f"ST magnitudes are only supported for HST and JWST filters, not {band!r}")
    mag, flux = values.get("mag", ""), values.get("flux", "")
    if (
        not (mag or flux)
        or mag.startswith("<")
        or flux.startswith(">")
        or (mag or flux)[1:2] in {"<", ">"}
    ):
        raise ValueError("Expected a measurement, >mag or <flux upper limit")
    is_limit = upper_limit(values)
    if flux and is_limit and Decimal(number(flux)) <= 0:
        raise ValueError("A flux upper bound must be positive")
    for k in ("mag_err", "flux_err"):
        if values.get(k) and Decimal(values[k]) < 0:
            raise ValueError(f"Negative uncertainty in {k}")
    epoch = values["time"]
    if meta["time_pub_type"] in {"MJD", "JD", "HJD", "BJD", "phase"} and not Decimal(epoch).is_finite():
        raise ValueError("Non-finite time")
    extra = {"mjd_err": "0.5"} if meta["time_pub_type"] == "UT_date" else {}
    frame, delay = TIME_FRAMES.get(meta["time_pub_type"], ("", ""))
    if frame:
        extra["mjd_err"] = delay
    if meta["time_pub_type"] == "phase":
        factor = 1 + Decimal(meta["redshift"]) if meta["phase_frame"] == "rest" else Decimal(1)
        if factor <= 0:
            raise ValueError("Invalid rest-frame dilation")
        extra.update(
            phase_pub=epoch, mjd=decimal_string(Decimal(meta["time_zero_mjd"]) + factor * Decimal(epoch))
        )
    if flux:
        system = "AB"
    # A known filter with two possible systems. Keep the published magnitude for timing only.
    undecided = auto and system == "unknown" and info[2] == "filtered"
    if undecided:
        info = (*info[:2], "unknown", "")
    column = table["columns"]["mag" if mag else "flux"]
    r = p.add(
        key,
        n,
        column,
        epoch,
        band,
        mag,
        values.get("mag_err", ""),
        passband=info,
        flux=flux,
        ferr=values.get("flux_err", ""),
        tel=telescope,
        telescope=telescope or "unknown",
        instrument=instrument or "unknown",
        obs_id_pub=values.get("observation_id", ""),
        limit=is_limit,
        mag_sys=system,
        system_pub=published,
        magsys_basis="stated_in_table"
        if published
        else ("unknown" if system == "unknown" else "configured"),
        **extra,
    )
    if auto:
        r["filter_basis"] = "inferred_from_context"
        r["source_telescope"] = r["facility_pub"] = values.get("telescope", "")
        r["source_instrument"] = values.get("instrument", "")
        if r["source_telescope"] or r["source_instrument"]:
            r["facility_basis"] = "stated_in_table"
        elif telescope or instrument:
            r["facility_basis"] = "inferred_from_context"
            r["facility_note"] = "Facility inferred from the published filter label"
    if not published and system != "unknown":
        if auto and not flux:
            r["magsys_basis"] = "inferred_from_instrument_default"
            swift = info[1].startswith("Swift/")
            r["system_inference"] = (
                f"AB assumed for {band}" + (", compared with other data at calibration" if swift else "")
                if swift or space.pivot(info[1])
                else f"Usual magnitude system for {band}"
            )
        else:
            r["system_inference"] = "Physical flux density" if flux else "Configured magnitude system"
    if assumed_camera:
        r["_issues"].add(CAMERA_NOTE)
    if undecided:
        r["_issues"].add(SYSTEM_NOTE)
    if frame:
        r["_issues"].add(f"{frame.capitalize()} time, no light-travel correction")
    if not Decimal(r["mjd"]).is_finite():
        raise ValueError("Non-finite time")
    if flux and "yes" in {r["mw_ext"], r["host_ext"]}:
        # Apply an additive magnitude restoration to flux via the corresponding scale factor.
        delta = table.get("extinction_mag", {}).get(band)
        r["mag_obs_status"] = "not_restorable" if delta is None else "flux_restored"
    unknown = r["passband_class"] == "unknown" and not undecided
    pre = r["epoch_class"] == "before_reference"
    automatic = p.project.automatic
    early = pre and is_limit and (
        automatic
        or table.get("keep_early_limits", False)
        or Decimal(r["mjd"]) >= p.project.t0 - p.project.pre_limit_days
    )
    r.update(unknown_filter="yes" if unknown else "no", early_limit="yes" if early else "no")
    # Before the first detection there can also be fluxes without a significant signal.
    if pre and not early and not (automatic and not is_detection(values, is_limit)):
        r["_reject"] = "Before reference epoch"
    if "unknown" in (r["mw_ext"], r["host_ext"]):
        r["_issues"].add("Uncertain extinction treatment")
    return r


def has_gaia_filters(data, table):
    """Whether an automatic table also has a BP filter, so that rp could be Gaia RP."""
    column = table["columns"].get("filter")
    return bool(table.get("auto") and column) and any(
        re.search(r"(?i)(?:^|[^a-z]|g)bp$", row[column]) for _, row in records(data, table)
    )


def read_tables(p):
    tables = p.project.papers[p.meta["bibcode"]].get("tables")
    if not tables:
        raise ValueError(f"{p.id}: configure tables and column mappings before extraction")
    for key, table in tables.items():
        if not re.fullmatch(r"[\w.+-]+", key) or "__" in key:
            raise ValueError(f"Invalid series ID {key!r}")
        n = 0
        try:
            spec = p.series[key] = definition(p.project, table)
            name = spec["src_file"]
            data = p.data(name)
            if table.get("sha256", p.hashes[name]) != p.hashes[name]:
                raise ValueError("Wrong source SHA-256")
            seen = {}
            gaia = has_gaia_filters(data, table)
            previous_object = ""
            for n, row in records(data, table):
                if table.get("carry_object"):
                    column = table["columns"]["object"]
                    previous_object = row[column] or previous_object
                    if not previous_object:
                        raise ValueError("First data record must name an object")
                    row[column] = previous_object
                if any(row[k] != v for k, v in table.get("where", {}).items()):
                    continue
                values = cell_values(row, table)
                if "object" in values and not p.project.matches(values["object"]):
                    continue
                if table.get("auto"):
                    if not (values.get("mag") or values.get("flux")):
                        continue
                    values["filter"] = values.get("filter") or table.get("filter", "unknown")
                measurement(values)
                r = populate(p, key, n, table, values, gaia)
                label = table.get("row_label")
                if table.get("set_aside"):
                    r["_reject"] = table["set_aside"]
                elif label and row[label["column"]] not in label["keep"]:
                    r["_reject"] = f"Row labelled {row[label['column']]!r} in {label['column']}"
                elif table.get("title_warning"):
                    r["_issues"].add(TITLE_NOTE)
                # Equal numbers alone need not be the same exposure. Require an explicit ID.
                if r["obs_id_pub"] and not r["_reject"]:
                    signature = tuple(
                        r[k]
                        for k in (
                            "obs_id_pub",
                            "mjd",
                            "filter_id",
                            "mag",
                            "mag_err",
                            "flux",
                            "flux_err",
                            "mag_sys",
                            "det_flag",
                            "telescope",
                            "instrument",
                        )
                    )
                    first = seen.setdefault(signature, r)
                    if first is not r:
                        link(r, first, "published repeat")
            if not p.count[key]:
                raise ValueError(f"No matching measurements for {p.project.name}")
        except (KeyError, ValueError, TypeError, InvalidOperation, csv.Error) as exc:
            raise ValueError(f"{p.id}/{key} record {n}: {exc}") from exc
    return p.rows


# Match full field names. For example, "absMag" and "drMag" are not apparent magnitudes.
ALIASES = {
    "object": "object objectname target targetname sn snname transient name iauname objid",
    "filter": "filter band passband filtername filt flt bandpass",
    "mag": "mag magnitude apparentmag apparentmagnitude magobs obsmag magmag m abmag magab vegamag magvega",
    "mag_err": "emag magerr magerror magunc maguncertainty magnitudeerror magnitudeerr dm dmag errmag sigmamag",
    "flux": "flux fluxdensity fnu",
    "flux_err": "eflux fluxerr fluxerror fluxunc fluxdensityerror efnu fnuerr dflux",
    "system": "magsys magsystem magnitudesystem system zpsys",
    "telescope": "telescope tel observatory facility",
    "instrument": "instrument inst camera detector",
    "limit": "upperlimit isupperlimit uplim limit ulim islimit ul",
    "observation_id": "obsid observationid exposureid expid",
}
TIMES = {
    "MJD": "mjd mjdd mjdday mjddays mjdobs obsmjd modifiedjuliandate mjdutc",
    "JD": "jd jdd jdday jddays jdobs juliandate jdutc",
    "HJD": "hjd hjdd hjdday hjddays hjdutc heliocentricjuliandate",
    "BJD": "bjd bjdd bjdday bjddays bjdtdb bjdutc barycentricjuliandate",
    "UT_date": "date utdate dateut utcdate dateutc datetime dateobs iso isot",
}
BLANK = ["", "NA", "NaN", "nan", "null", "--", "...", "…", r"\nodata", r"\ldots", r"\cdots"]


DOUBTFUL = {"other", "mixed", "aside"}


def field_key(label):
    return re.sub(r"[^a-z0-9]", "", label.casefold().replace("μ", "u"))


def described(name, data):
    """File name and caption of a table, and any table notes, as plain text."""
    head = text_of(data[:16384])
    caption = re.search(r"(?im)^(?:Table:|\\tablecaption\{)(.*)", head)
    notes = re.findall(r"(?im)^(?:Note \(|\\tablecomments\{)(.*)", head)
    title = Path(name).stem + " " + (caption[1] if caption else "")
    return title.replace("_", " "), " ".join(notes)


OTHER = (
    r"(?:pre[- ]?explosion|progenitor|comparison stars?|standard stars?|host galaxy|"
    r"pre[- ]+(?:and|&) post[- ]?explosion)"
)
SUPERNOVA = r"(?:SNe?|supernovae?|transient|post[- ]?explosion)"
AND = r"(?:\band\b|&|\+|\bplus\b)"


def judge_title(title, notes=""):
    """Say what a table title makes doubtful. The contents are read either way.

    Returns the kind and the words that decided it. The kinds are
      other      only about something other than the supernova
      mixed      about both, or about supernova data that were corrected for the host
      synthetic  photometry calculated from observed spectra
      aside      models, or synthetic data of unclear origin
    """
    text = f"{title} {notes}"
    model = re.search(
        r"(?i)\b(?:model(?:l?ed)?|simulated|theoretical)\s+(?:\S+\s+){0,2}"
        r"(?:light ?-?curves?|photometry|magnitudes)\b", title,
    )
    if re.search(r"(?i)\bsynthetic\b", title) or model:
        if model := model or re.search(r"(?i)\b(?:model\w*|simulat\w*|theoretical|hydrodynamic\w*)\b", text):
            return "aside", f"model or simulated photometry ({model[0]})"
        if not re.search(r"(?i)spectr(?:a|um|al|o)", text):
            return "aside", "synthetic photometry, not stated to come from observed spectra"
        return "synthetic", "synthetic photometry from spectra"
    match = re.search(rf"(?i)\b{OTHER}\b|^pre[ -](?:phot|flux)", title)
    if not match:
        return "", ""
    mixed = (
        rf"\b{OTHER}\b[^.;]*{AND}[^.;]*\b{SUPERNOVA}\b",
        rf"\b{SUPERNOVA}\b[^.;]*{AND}[^.;]*\b{OTHER}\b",
        r"pre[- ]+(?:and|&) post[- ]?explosion",
        r"host galaxy[- ](?:subtract|extinction|redden|contaminat|correct|template|light)",
        rf"\b(?:calibrated|relative|compared)\b[^.;]*\b{OTHER}\b",
    )
    if any(re.search("(?i)" + pattern, title) for pattern in mixed):
        return "mixed", match[0]
    return "other", match[0]


def separating_label(data, spec, target):
    """A column that tells supernova rows from the others in a table with a doubtful title."""
    rows = [row for _, row in records(data, spec)]
    if not rows:
        return
    objects = ALIASES["object"].split()
    labels = "label type kind class category source component stage epochtype note notes comment comments"
    for column in rows[0]:
        key = field_key(column)
        if key not in objects and key not in labels.split():
            continue
        values = {row[column] for row in rows}
        if values & set(BLANK):
            continue
        other = {v for v in values if re.search(rf"(?i)\b(?:{OTHER}|host|stars?|galaxy)\b", v)}
        keep = {
            v for v in values - other
            if object_key(v) == object_key(target) or re.search(rf"(?i)\b{SUPERNOVA}\b", v)
        }
        # A name like SN 2020abc in an object column has to be the target itself.
        if key in objects:
            keep = {v for v in keep if object_key(v) == object_key(target) or not re.search(r"\d", v)}
        if keep and (other or (key in objects and values - keep)):
            return {"column": column, "keep": sorted(keep)}


def layout(name, data, report=print):
    """Find a real header before reading the measurements. Do not guess from their values."""
    head = text_of(data[:16384])
    if "byte-by-byte" in head.lower():
        rows = parse_mrt(data)
        if rows:
            return {"format": "mrt"}, rows[0]
        report(f"  Skipped {name} | could not read the fixed-width table")
        return
    if name.lower().endswith(".tex"):
        header = re.findall(r"\\colhead\{([^{}]*)\}", head.partition(r"\startdata")[0])
        if header and r"\startdata" in head:
            header = [s.strip().replace("$", "") for s in header]
            return {"format": "tex", "header": header}, header
        report(f"  Skipped {name} | no supported AAS LaTeX header and data block")
        return
    for n, line in enumerate(head.splitlines()[:100], 1):
        line = line.lstrip("# ").strip()
        fmt = "tsv" if "\t" in line else "csv" if "," in line else "whitespace"
        if fmt == "whitespace":
            header = line.split()
        else:
            header = next(csv.reader([line], delimiter="\t" if fmt == "tsv" else ","))
            header = [s.strip() for s in header]
        if len(header) >= 2 and any(field_key(h) in TIME_LABELS for h in header):
            return {"format": fmt, "header": header, "skip_rows": n}, header
    report(f"  Skipped {name} | no recognized MJD, JD, HJD, BJD or date header")


TIME_LABELS = {alias for aliases in TIMES.values() for alias in aliases.split()}


def flux_unit(label):
    match = re.search(r"(?i)([umµμ]?jy)(?:\W|$)", label)
    if match:
        return {"jy": "Jy", "mjy": "mJy", "ujy": "uJy"}[field_key(match[1])]


def wide_band(label):
    """Filter named by the heading of a per-filter column, and whether it is a new-style heading."""
    # In wide tables gmag and Gmag can refer to different systems.
    # Leave out gp, rp, ip and zp, since rp can be a Gaia filter and zp a zero point.
    if m := re.fullmatch(r"(UVW[12]|UVM2|[ugrizyUBVRIJH]|Ks|W[12])(?:[_ ]?[Mm]ag)?", label):
        return m[1], ""
    if m := re.fullmatch(r"([YK])(?:[_ ]?[Mm]ag)?", label):
        return m[1], "bare" if m[1] == label else ""
    if m := re.fullmatch(r"((?i:ATLAS[_ -]?)?(?:o|c|(?i:orange|cyan)))(?:[_ ]?[Mm]ag)?", label):
        return m[1], "atlas"
    cameras = r"(?:(?:HST|JWST|WFC3|UVIS\d?|IR|ACS|WFC|HRC|SBC|WFPC2|NIRCam|NIRISS|MIRI)[_ /.-]*)*"
    if m := re.fullmatch(rf"(?i)({cameras}FQ?\d+[A-Z]+2?)(?:[_ ]?mag)?", label):
        if space.find_name(m[1]):
            return m[1], "space"
    return None, ""


def left_out(header, used):
    """Columns that look like magnitudes or fluxes but were not read."""
    def looks(label):
        key = field_key(label)
        if re.match(r"(?i)[elnqrfu]_", label) or re.search(
            r"err|unc|sig|sys|lim|flag|ref|zp|image|^d(?:mag|flux)$|^e(?:mag|flux|fnu)$", key
        ):
            return False
        return (
            "mag" in key
            or "flux" in key
            or "fnu" in key
            or wide_band(label)[0]
            or re.fullmatch(r"(?i)[ugrizybvjhkwoc]['′ps]?|[ri]c|k_s|w[1-4]|g?_?[br]p", label)
        )

    return [h for h in header if h not in used and looks(h)]


def mappings(name, data, digest, report=print):
    result = layout(name, data, report)
    if not result:
        return
    spec, header = result
    fields = {field_key(h): h for h in header}

    def find(aliases):
        return next((fields[a] for a in aliases.split() if a in fields), None)

    for kind, aliases in TIMES.items():
        if epoch := find(aliases):
            break
    else:
        report(f"  Skipped {name} | no recognized MJD, JD, HJD, BJD or date column")
        return
    units = {}
    if spec["format"] == "mrt":
        for line in text_of(data[:16384]).splitlines():
            m = re.match(r"\s*\d+(?:\s*-\s*\d+)?\s+[AIFEaife]\d[\d.]*\s+(\S+)\s+(\S+)", line)
            if m:
                units[m[2]] = m[1]
    for h in header:
        if unit := flux_unit(h):
            key = field_key(h).removesuffix(field_key(unit))
            fields.setdefault(key, h)
            units[h] = unit
    cols = {key: h for key, aliases in ALIASES.items() if (h := find(aliases))}
    # Some machine-readable tables label the observed magnitude omag, with
    # l_omag and e_omag alongside it. Require a separate passband column.
    if "filter" in cols and "mag" not in cols and "omag" in fields:
        cols["mag"] = fields["omag"]
        if "eomag" in fields:
            cols["mag_err"] = fields["eomag"]
        if "lomag" in fields:
            cols["limit"] = fields["lomag"]
    cols["time"] = epoch
    spec.update(src_file=name, auto=True, sha256=digest, columns=cols, time_type=kind, missing=BLANK)
    if "object" not in cols:
        spec["single_object"] = True
    title = described(name, data)[0]
    if space.cameras_named(title) or re.search(r"\b(?:HST|JWST)\b", title):
        spec["caption"] = title

    def say_left_out(used):
        if columns := left_out(header, used):
            report(f"  Left out of {name} | columns not read as photometry: {', '.join(columns)}")

    if "mag" in cols or "flux" in cols:
        if "mag" in cols:
            cols.pop("flux", None)
            cols.pop("flux_err", None)
            key = "mag"
            if field_key(cols[key]) in {"magab", "abmag", "magvega", "vegamag"}:
                spec["system"] = "AB" if "ab" in field_key(cols[key]) else "Vega"
        else:
            key = "flux"
            cols.pop("system", None)
            cols.pop("mag_err", None)
            unit = flux_unit(units.get(cols[key], ""))
            if not unit:
                raise ValueError("flux density requires an explicit Jy, mJy or uJy unit")
            err_unit = flux_unit(units.get(cols.get("flux_err"), ""))
            if err_unit and err_unit != unit:
                raise ValueError("flux and error use different units")
            spec["flux_unit"] = unit
        if key + "_err" not in cols and (error := find("error err sigma uncertainty")):
            cols[key + "_err"] = error
        if "limit" not in cols and (flag := find("l" + key)):
            cols["limit"] = flag
        if "filter" not in cols:
            spec["filter"] = "unknown"
        yield spec
        say_left_out(set(cols.values()))
        return
    found = set()
    if "filter" not in cols:
        orange = any(re.search(r"(?i)o$|orange$", wide_band(h)[0] or "") for h in header)
        for label in header:
            band, style = wide_band(label)
            if not band:
                continue
            mapping = dict(cols, mag=label)
            errors = {f"e_{label}", f"{label}_err", f"e_{band}", f"{band}err", f"{band}_err"}
            if error := next((h for h in header if h in errors), None):
                mapping["mag_err"] = error
            # A bare c can mean many things. Require some sign that it is ATLAS cyan.
            atlas = re.search(r"\bATLAS\b", " ".join([title, *header]).replace("_", " "), re.I)
            if band == "c" and not (orange or error or atlas):
                continue
            # A bare K or Y can also be another quantity. Require an error column.
            if style == "bare" and not error:
                continue
            if style and "limit" not in cols and (flag := next(
                (h for h in header if h in {f"l_{label}", f"l_{band}"}), None
            )):
                mapping["limit"] = flag
            found.update(mapping.values())
            yield dict(spec, columns=mapping, filter=band)
    if found:
        say_left_out(found)
        return
    unread = left_out(header, set(cols.values()))
    report(
        f"  Skipped {name} | no supported magnitude or flux column"
        + (f" (not recognized: {', '.join(unread)})" if unread else "")
    )


def detected(row, spec):
    """Whether a record is a detection. Reading the table later reports a malformed one."""
    values = cell_values(row, spec)
    try:
        measurement(values)
        return is_detection(values, upper_limit(values))
    except (ValueError, InvalidOperation):
        return False


def saved_epoch(first, detections):
    """The entry that a paper adds to an automatic phase zero."""
    if detections:
        return {"first_detection_mjd": str(min(detections))}
    return {"first_limit_mjd": str(min(first))}


def update_epochs(config, root, report=print):
    """Read again the tables of papers whose first epoch was saved by an earlier version.

    That epoch could be an upper limit, and must not be compared with first detections.
    """
    target = {**config["target"], "reference_mjd": 0}
    for code, paper in config["papers"].items():
        if OLD_EPOCH not in paper:
            continue
        p = Paper(code, project_from_mapping({**config, "target": target}, root))
        rows = [r for r in read_tables(p) if not r["_reject"]]
        kinds = {name: judge_title(*described(name, p.data(name)))[0] for name in {r["src_file"] for r in rows}}
        rows = [r for r in rows if kinds[r["src_file"]] not in DOUBTFUL]
        old = paper.pop(OLD_EPOCH)
        if rows:
            found = [Decimal(r["mjd"]) for r in rows if is_detection(r, r["det_flag"] == "upper_limit")]
            paper.update(saved_epoch([Decimal(r["mjd"]) for r in rows], found))
        new = paper.get("first_detection_mjd")
        report(
            f"  Updated {code} from an earlier version | earliest measurement MJD {old}, "
            + (f"first detection MJD {new}" if new else "no detection")
        )


def first_epochs(data, spec):
    """First measurement and first detection by object, with counts.

    Also fingerprint complete rows of mirrored MRTs.
    """
    cols = spec["columns"]
    epochs = {}
    counts = Counter()
    blank = 0
    content = hashlib.sha256() if spec["format"] == "mrt" else None
    quantity = cols.get("mag") or cols["flux"]
    for n, row in records(data, spec):
        if content is not None:
            if n == 1:
                content.update(repr(tuple(h.casefold() for h in row)).encode())
            content.update(repr(tuple(row.values())).encode())
        if row[quantity] in BLANK:
            blank += 1
            continue
        name = row[cols["object"]] if "object" in cols else ""
        if "object" in cols and name in BLANK:
            raise ValueError(f"missing object in record {n}")
        time = row[cols["time"]]
        if spec["time_type"] == "UT_date" and not epochs:
            if ":" in time:
                spec["time_type"] = "UT_datetime"
            elif "." in time:
                spec["time_type"] = "UT_decimal_day"
        mjd = Decimal(timestamp(time, spec["time_type"])[0])
        if not mjd.is_finite():
            raise ValueError(f"invalid epoch in record {n}")
        key = object_key(name)
        counts[key] += 1
        label, first, detection = epochs.get(key, (name, mjd, None))
        if mjd < first:
            label, first = name, mjd
        if (detection is None or mjd < detection) and detected(row, spec):
            detection = mjd
        epochs[key] = (label, first, detection)
    signature = None
    if content is not None:
        signature = (content.digest(), quantity, spec.get("flux_unit"), spec.get("filter"))
    return epochs, counts, blank, signature


def plain_text(tex):
    """Readable sentences from LaTeX, without comments, citations or commands."""
    text = re.sub(r"(?<!\\)%.*", "", tex)
    text = re.sub(r"\\(?:cite\w*|ref|label)\*?\s*(?:\[[^\]]*\]\s*)*\{[^}]*\}", " ", text)
    text = re.sub(r"\\pm\b", " +/- ", text)
    text = re.sub(r"\\(?:approx|simeq|sim|equiv)\b", " = ", text)
    text = re.sub(r"\\[A-Za-z]+\*?|\\[^A-Za-z]", " ", text)
    text = re.sub(r"[{}$~]", " ", text)
    text = re.sub(r"\b(\d{2}),(\d{3})\b", r"\1\2", text)
    sentences = re.split(r"(?<=[.!?])\s+(?=[A-Z])|\n\s*\n", text)
    return [" ".join(s.split()) for s in sentences]


# A date labelled MJD or JD, or given as t_0 = 60082.75. "MJD - 60000" is a shift, not a date.
DATE = re.compile(
    r"\b[HB]?M?JD(?:\s*_\s*\w{1,9})?(?:[\s=:(]|\b(?:of|is|at|date|day)\b)*(?P<a>\d{5,7}(?:\.\d+)?)(?![\d-])"
    r"|\b(?P<b>\d{5,7}(?:\.\d+)?)\s*\(?M?JD\b(?!\s*[=\d])"
    r"|\bt\s*_\s*(?:0|exp\w*)\s*=\s*(?P<c>\d{5,7}(?:\.\d+)?)(?![\d-])"
)
PHASE_ZERO = re.compile(
    r"(?i)\bphase\s*(?:=|of|is)?\s*(?:0|zero)\b|\b(?:MJD|JD)\s*_?\s*0\b"
    r"|\b(?:reference|zero[- ]?point|zero)\b.{0,80}\b(?:phases?|epoch|time|date|MJD)\b"
    r"|\bphases?\b.{0,80}\b(?:relative|respect|refer\w*|measured|since|from)\b"
)
EXPLOSION = re.compile(r"(?i)\bexplo(?:sion|ded)\b|\bfirst[- ]light\b|\bshock breakout\b|\bt\s*_\s*(?:0|exp)")
# Not an explosion date: a peak, or an observation some days before or after the explosion.
OTHER_DATE = re.compile(r"(?i)\b(?:peak|maxim\w+)\b")
OBSERVATION = re.compile(
    r"(?i)\b(?:non-?detect\w*|discover\w*|spectr\w+)\b"
    r"|\b(?:days?|hours?|hrs?|d|weeks?|months?|years?|yr)\b.{0,20}\b(?:before|after|since|post)\b"
)


def phase_zero_in_text(paper, target, report=print):
    """Phase zero or explosion date stated in the paper's LaTeX.

    A sentence that defines phase zero takes priority over one that gives an explosion date. Each has
    to contain a single date. Dates more than a day apart are ambiguous, and none is used.
    """
    defined, explosion = [], []
    names = sorted(n for n in paper.files() if n.startswith("source/") and n.lower().endswith((".tex", ".ltx")))
    for name in names:
        for sentence in plain_text(text_of(paper.file(name).read_bytes())):
            dates = set()
            for m in DATE.finditer(sentence):
                value = Decimal(m["a"] or m["b"] or m["c"])
                value -= Decimal("2400000.5") if value > 2400000 else 0
                if 30000 < value < 100000:
                    dates.add(value)
            others = re.findall(r"\b(?:SN|AT)\s*[12]\d{3}[a-zA-Z]+\b", sentence)
            if (
                len(dates) != 1
                or OTHER_DATE.search(sentence)
                or (others and object_key(target) not in map(object_key, others))
            ):
                continue
            if PHASE_ZERO.search(sentence):
                defined.append((dates.pop(), name, sentence))
            elif EXPLOSION.search(sentence) and not OBSERVATION.search(sentence):
                explosion.append((dates.pop(), name, sentence))
    found = defined or explosion
    if not found:
        report("  No phase zero or explosion date found in the LaTeX source")
        return {}
    values = [value for value, _, _ in found]
    if max(values) - min(values) > 1:
        report("  Conflicting phase zero dates in the LaTeX source: " + ", ".join(map(str, sorted(set(values)))))
        return {}
    value = Counter(values).most_common(1)[0][0]
    name, sentence = next((n, s) for v, n, s in found if v == value)
    m = next(m for m in DATE.finditer(sentence))
    quote = sentence[max(0, m.start() - 100) : m.end() + 100].strip()
    report(f"  Phase zero in {name} | MJD {value} | ...{quote}...")
    return {"text_mjd": str(value), "text_source": f"{name}: {quote}"}


def trial(paper, spec, target):
    """Read a table that will be set aside, so that a malformed one cannot stop the run."""
    raw = {
        "target": {"name": target, "reference_mjd": 0, "mw_ebv": 0},
        "papers": {paper.code: {"tables": {"trial": spec}}},
    }
    project = project_from_mapping(raw, paper.root.parent.parent, papers_dir=paper.root.parent)
    read_tables(Paper(paper.code, project))


def set_extinction(data, spec, stated):
    """Record how the values were treated for extinction, and what says so."""
    # The columns of other filters are photometry too, not another version of this one.
    header = [h for h in next(records(data, spec))[1] if not wide_band(h)[0]]
    found = extinction.detect(data, spec, header)
    if stated:
        names = " and ".join(f"{key}={value}" for key, value in stated.items())
        evidence = [f"{names} {BY_USER}"]
        if len(stated) < 2 and found:
            evidence.append(found["extinction_evidence"])
        found = {"mw_ext": "unknown", "host_ext": "unknown"} | found | stated
        found["extinction_evidence"] = " | ".join(evidence)
    spec.update(found)


def discover(paper, *, target, stated=None, report=print):
    """Use only active downloads and derived tables, never stale files from earlier runs.

    stated has the mw_ext and host_ext given by the user, which take priority over the tables.
    """
    candidates, objects, seen, mirrors = [], {}, {}, {}
    hashes = {**paper.files(), **paper.derivatives}
    report(f"Inspecting tables for {target or 'photometry'} | {paper.root / 'tables/index.csv'}")
    # Prefer the journal release when arXiv includes the same table.
    ordered = sorted(paper.tables, key=lambda t: t[1].startswith("source/eprint_"))
    for kind, source, _, extracted, _ in ordered:
        # The MRT CSV is a second copy of the same fixed-width publication.
        if kind in {"MRT", "WISeREP"}:
            continue
        name = extracted or source
        if Path(name).suffix.lower() not in TEXT_TABLES | {".tex"}:
            report(f"  Skipped {name} | unsupported file format")
            continue
        digest = hashes[name]
        if digest in seen:
            report(f"  Skipped {name} | identical file to {seen[digest]}")
            continue
        seen[digest] = name
        data = paper.file(name).read_bytes()
        kind, words = judge_title(*described(name, data))
        try:
            for spec in mappings(name, data, digest, report):
                epochs, counts, blank, signature = first_epochs(data, spec)
                col = spec["columns"].get("mag") or spec["columns"]["flux"]
                if signature and signature in mirrors:
                    report(f"  Skipped {name} | duplicate table, same rows as {mirrors[signature]}")
                    continue
                if signature:
                    mirrors[signature] = name
                if blank:
                    report(f"  Skipped {blank:,} blank measurements in {name} ({col})")
                if epochs:
                    candidates.append((spec, epochs, counts, kind, words))
                    # Names in a table of comparison stars say nothing about the target.
                    if kind not in DOUBTFUL:
                        objects.update({key: entry[0] for key, entry in epochs.items() if key})
        except (ValueError, InvalidOperation, csv.Error) as exc:
            report(f"  Skipped {name} | {exc}")
            warnings.warn(f"Skipped {name}: {exc}", stacklevel=2)
    if not candidates:
        raise ValueError(
            f"No supported photometry table for {paper.code}. Inspect {paper.root / 'tables/index.csv'} "
            f"and manifest.json. Add any missing tables to {paper.root / 'source/manual'} and rerun."
        )
    if not target and len(objects) > 1:
        choices = ", ".join(sorted(objects.values())[:12])
        raise ValueError(f"Several objects in {paper.code}. Specify target= with an object name ({choices}).")
    if target and objects and object_key(target) not in objects:
        choices = ", ".join(sorted(objects.values())[:12])
        raise ValueError(f"No measurements for {target!r} in {paper.code}. Found {choices}.")
    target = target or next(iter(objects.values()), None)
    names = set(re.findall(r"\b(?:SN|AT|Supernova)\s*[12]\d{3}[a-zA-Z]+\b", paper.title))
    if not target:
        if len(names) > 1:
            raise ValueError("Multiple targets in the title and no object column. Supply explicit mappings.")
        target = next(iter(names), paper.code)
    if not objects and names and target not in names and object_key(target) not in {
        object_key(s.replace("Supernova", "SN")) for s in names
    }:
        report(f"  WARNING The title names {', '.join(sorted(names))}. Check target {target!r}.")
    tables, first, detections = {}, [], []
    for spec, starts, counts, kind, words in candidates:
        name = spec["src_file"]
        if kind in DOUBTFUL and kind != "aside" and (
            "" in starts or object_key(target) not in starts
        ):
            data = paper.file(name).read_bytes()
            if label := separating_label(data, spec, target):
                spec["row_label"] = label
                if spec["columns"].pop("object", None):
                    spec["single_object"] = True
                starts, counts, _, _ = first_epochs(data, spec)
        if "" in starts and len(objects) > 1:
            report(f"  Skipped {name} | missing object names in a multi-object paper")
            continue
        key = "" if "" in starts else object_key(target)
        entry = starts.get(key)
        other = sum(counts.values()) - counts[key]
        if other:
            report(f"  Skipped {other:,} measurements of other objects in {name}")
        if entry:
            verdict = ""
            if "row_label" in spec:
                kept = ", ".join(spec["row_label"]["keep"])
                verdict = f" | kept only rows labelled {kept} in {spec['row_label']['column']}"
            elif kind == "aside":
                spec["set_aside"] = words[0].upper() + words[1:]
            elif kind == "other" and not other:
                spec["set_aside"] = f"Table title is not about the supernova ({words})"
            elif kind == "mixed" and not other:
                spec["title_warning"] = True
                verdict = f" | kept with a warning, the title also mentions {words}"
            elif kind == "synthetic":
                spec["synthetic"] = True
                verdict = " | synthetic photometry from spectra"
            if kind in DOUBTFUL and "set_aside" not in spec:
                # Such tables cannot set phase zero, so limits before it must not be lost.
                spec["keep_early_limits"] = True
            if "set_aside" in spec:
                verdict = f" | set aside in the master table: {spec['set_aside']}"
                try:
                    trial(paper, spec, target)
                except (ValueError, OSError) as exc:
                    report(f"  Skipped {name} | {spec['set_aside']}, and it could not be read: {exc}")
                    continue
            set_extinction(paper.file(name).read_bytes(), spec, stated or {})
            tables[f"series{len(tables) + 1}"] = spec
            if kind not in DOUBTFUL:
                first.append(entry[1])
                detections += [entry[2]] if entry[2] is not None else []
            col = spec["columns"].get("mag") or spec["columns"]["flux"]
            label = f"no object column, assuming {target}" if not key else entry[0]
            report(
                f"  Found {counts[key]:,} measurements in {name} | {spec['time_type']}, {col}, {label}{verdict}"
            )
            if "extinction_evidence" in spec:
                report(
                    f"    Corrected for extinction | Milky Way {spec['mw_ext']}, host {spec['host_ext']}"
                    f" | {spec['extinction_evidence']}"
                )
    if not tables:
        raise ValueError(f"No measurements for {target!r} in {paper.code}.")
    # Tables with a doubtful title never set phase zero. Without any other table, use the date in the text.
    stated = stated or {}
    if first:
        return target, stated | saved_epoch(first, detections) | {"tables": tables}
    return target, stated | phase_zero_in_text(paper, target, report) | {"tables": tables}
