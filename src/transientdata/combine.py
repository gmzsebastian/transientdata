"""Combine all extracted rows, verifying their identities and selection links."""

import csv
import math
import tempfile
from collections import Counter
from decimal import Decimal
from pathlib import Path

NAME = "master_photometry"
PHASE = "phase_days"
REQUIRED = {
    "row_id",
    "bibcode",
    "paper_id",
    "dataset_id",
    "status",
    "selected",
    "selected_row_id",
    "linked_row_id",
    "selection_reason",
    "warning",
    "mjd",
    "band_id",
    "mag",
    "mag_err",
    "mag_sys",
    "mag_obs",
    "mag_obs_status",
    "flux",
    "flux_err",
    "flux_unit",
    "det_flag",
    "lambda_eff_A",
    "filter_id",
    "telescope",
    "instrument",
    "is_synthetic",
    "src_file",
    "src_row",
    "src_col",
}


def read_papers(folder=None, *, project):
    """Preserve all original strings. Reject partial batches and broken identities."""
    folder = project.paths().output if folder is None else Path(folder)
    paths = sorted(folder.glob("*.csv"))
    if not paths:
        raise FileNotFoundError(f"No per-paper CSVs in {folder}")
    expected = set(project.papers)
    missing = expected - {p.stem for p in paths}
    unexpected = {p.stem for p in paths} - expected
    if unexpected:
        raise ValueError(f"Unexpected files in photometry/: {sorted(unexpected)}")
    if missing:
        raise ValueError(
            f"Missing extracted papers: {sorted(missing)}. Run extract_photometry(project)."
        )

    fields, rows, ids = [], [], {}
    for path in paths:
        with path.open(encoding="utf-8-sig", newline="") as f:
            reader = csv.DictReader(f, strict=True)
            header = reader.fieldnames or []
            if not fields:
                fields = header.copy()
            if (
                len(header) != len(set(header))
                or "" in header
                or PHASE in header
                or REQUIRED - set(header)
                or set(header) != set(fields)
            ):
                raise ValueError(f"{path.name}: inconsistent or incomplete column names")
            start = len(rows)
            for r in reader:
                where = f"{path.name} line {reader.line_num}"
                if None in r or None in r.values():
                    raise ValueError(f"{where}: incorrect field count")
                project.verify(r)
                rid = r["row_id"]
                if not rid or rid in ids or r["bibcode"] != path.stem:
                    raise ValueError(f"{where}: missing/duplicate ID or wrong bibcode for {rid!r}")
                status = {"included": "yes", "warning": "yes", "excluded": "no"}
                if r["status"] not in status or status[r["status"]] != r["selected"]:
                    raise ValueError(f"{where}: inconsistent status for {rid}")
                for key in ("mjd", "mag", "mag_obs", "flux", "mag_err", "flux_err", "lambda_eff_A"):
                    if r[key] and not math.isfinite(float(r[key])):
                        raise ValueError(f"{where}: non-finite {key}")
                if r["flux"] and r["flux_unit"] != "uJy":
                    raise ValueError(f"{where}: unexpected flux unit {r['flux_unit']}")
                if r["det_flag"] not in {"measurement", "upper_limit", "detection"}:
                    raise ValueError(f"{where}: unrecognized measurement type")
                r[PHASE] = format(Decimal(r["mjd"]) - project.t0, "f") if r["mjd"] else ""
                rows.append(r)
                ids[rid] = r["selected"]
            if len(rows) == start:
                raise ValueError(f"{path.name}: no records")

    for r in rows:
        rid, target, linked = (r[k] for k in ("row_id", "selected_row_id", "linked_row_id"))
        if (
            (target and ids.get(target) != "yes")
            or (linked and linked not in ids)
            or (r["selected"] == "yes" and target != rid)
        ):
            raise ValueError(f"{rid}: unresolved selection link. Re-run the full extraction.")
    rows.sort(key=lambda r: (Decimal(r["mjd"] or "Infinity"), r["row_id"]))
    fields.insert(fields.index("mjd") + 1, PHASE)
    return fields, rows


def write_csv(path, fields, rows):
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main(folder=None, output=None, *, project, report=print):
    """Write all rows to the master CSV."""
    folder = project.output if folder is None else Path(folder)
    output = project.workdir if output is None else Path(output)
    if output.resolve() != project.workdir:
        raise ValueError("Use the configured target directory for output")
    if output.resolve() == Path(folder).resolve():
        raise ValueError("Keep the master outside the per-paper input directory.")
    fields, rows = read_papers(folder, project=project)
    output.mkdir(parents=True, exist_ok=True)
    csv_path = output / (NAME + ".csv")
    with tempfile.TemporaryDirectory(dir=output) as tmp:
        staged = Path(tmp) / csv_path.name
        write_csv(staged, fields, rows)
        staged.replace(csv_path)
    counts = Counter(r["status"] for r in rows)
    report(
        f"  {len(project.papers)} paper{'s' if len(project.papers) != 1 else ''}, {len(rows):,} rows, "
        f"{counts['included'] + counts['warning']:,} selected ({counts['warning']:,} warnings), "
        f"{counts['excluded']:,} excluded"
    )
    return csv_path
