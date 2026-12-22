"""Validate the exported CSVs against the local publication files and readers."""

from __future__ import annotations

import csv
import hashlib
from collections import Counter

from . import extract as phot


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)


def main(*, project, check_individual=False, report=print):
    """Compare regenerated values, source bytes and selection links without writing."""
    batch = phot.compile_papers(project=project)
    exported = {}
    checks = Counter()
    problems = Counter()
    examples = []
    digests = {}

    def require(ok, test, detail):
        checks[test] += 1
        if not ok:
            problems[test] += 1
            if len(examples) < 12:
                examples.append(f"{test}  {detail}")

    def compare(name, original, actual, fields):
        diff = [k for k in fields if original.get(k) != actual.get(k)]
        require(not diff, name, (original["row_id"], diff))
        if diff and len(examples) < 12:
            k = diff[0]
            examples.append(f"{k}  expected {original.get(k)!r}, read {actual.get(k)!r}")

    fields = phot.columns(project)
    expected_files = {f"{b}.csv" for b in project.papers}
    actual_files = {f.name for f in project.output.glob("*.csv")}
    require(actual_files == expected_files, "File inventory", sorted(actual_files ^ expected_files))
    for code in project.papers:
        path = project.output / (code + ".csv")
        records = list(rows(path))
        require(bool(records) and list(records[0]) == fields, "Headers", code)
        for record in records:
            project.verify(record)
        require(len(records) == len(batch[code]), "Batch count", code)
        for local, saved in zip(batch[code], records, strict=False):
            compare("Replayed values", saved, {k: str(local.get(k, "")) for k in fields}, fields)
        if check_individual:
            single = phot.compile_papers(code, project=project)[code]
            require(len(records) == len(single), "Individual run count", code)
            for local, saved in zip(single, records, strict=False):
                rebuilt = {k: str(local.get(k, "")) for k in fields}
                compare("Individual vs batch", saved, rebuilt, fields)
        for row in records:
            rid = row["row_id"]
            require(row["bibcode"] == code and rid not in exported, "Bibcode and unique ID", rid)
            exported[rid] = row
            folder = project.sources / code
            file = (folder / row["src_file"]).resolve()
            if not file.is_relative_to(folder.resolve()):
                raise ValueError(f"Invalid source path for {rid}")
            if file not in digests:
                digests[file] = hashlib.sha256(file.read_bytes()).hexdigest()
            require(digests[file] == row["source_sha256"], "Source hashes", rid)
            expected_status = (
                "excluded" if row["selected"] == "no" else ("warning" if row["warning"] else "included")
            )
            require(row["status"] == expected_status, "Status", rid)

    selected = {i for i, r in exported.items() if r["selected"] == "yes"}
    for rid, r in exported.items():
        target = r["selected_row_id"]
        link = r["linked_row_id"]
        require(
            (not target or target in selected)
            and (not link or link in exported)
            and (rid not in selected or target == rid),
            "Selection links",
            rid,
        )
        require("Source differs from download manifest" not in r["warning"], "Manifest", rid)
        if rid in selected:
            require(bool(r["mjd"]) and bool(r["mag"] or r["flux"]), "Dated photometry", rid)
            require(r["det_flag"] != "measurement" or r["flux_unit"] == "uJy", "Signed units", rid)

    if problems:
        raise AssertionError(f"Discrepancies {dict(problems)}\n" + "\n".join(examples))
    result = {
        "papers": len(project.papers),
        "source_files": len(digests),
        "total": len(exported),
        "selected": len(selected),
        "contributing_papers": len({exported[i]["bibcode"] for i in selected}),
        "status": dict(Counter(r["status"] for r in exported.values())),
        "selected_types": dict(Counter(exported[i]["det_flag"] for i in selected)),
        "duplicate_review": sum(bool(exported[i]["duplicate_review"]) for i in selected),
        "checks": dict(checks),
    }
    report(
        f"  Passed {sum(checks.values()):,} checks on {len(exported):,} rows "
        f"from {len(digests):,} source file{'s' if len(digests) != 1 else ''}"
    )
    return result
