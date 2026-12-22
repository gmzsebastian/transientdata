"""Target, publication definitions and storage for one run. No process-wide state."""

from __future__ import annotations

import hashlib
import json
import math
import re
import shutil
import tempfile
import warnings
from dataclasses import dataclass, replace
from decimal import Decimal, InvalidOperation
from pathlib import Path

PACKAGE = Path(__file__).resolve().parent
RECIPE = "transientdata.json"
# Epochs saved for each paper, in the order they are used for an automatic phase zero.
EPOCHS = {
    "first_detection_mjd": "first detection",
    "first_limit_mjd": "from an upper limit or non-significant flux, no paper has a detection",
    "text_mjd": "stated in the paper text",
}
# Earlier versions saved the earliest measurement under this name, even if it was a limit.
OLD_EPOCH = "first_mjd"


def object_key(value: str) -> str:
    """Ignore case and spacing, but never match a substring or drop a suffix."""
    return "".join(value.casefold().split())


def unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate configuration key {key!r}")
        result[key] = value
    return result


@dataclass(frozen=True)
class Project:
    """Target and publication settings for one run.

    root     base directory for the run
    sources  publication inputs, one folder per publication ID (default root/papers)
    workdir  generated products (default root); per-paper CSVs go in workdir/photometry
    """

    root: Path
    name: str
    names: frozenset[str]
    t0: Decimal
    ebv: float
    rv: float
    pre_limit_days: Decimal
    fit: bool
    papers: dict
    registry: dict
    filters: dict
    fingerprint: str
    sources: Path
    workdir: Path
    automatic: bool = False  # phase zero was found from the papers

    @property
    def output(self):
        return self.workdir / "photometry"

    def matches(self, value):
        return object_key(value) in self.names

    @property
    def identity(self):
        return {
            "target_name": self.name,
            "reference_mjd": str(self.t0),
            "project_sha256": self.fingerprint,
        }

    def verify(self, row):
        if any(row.get(key) != value for key, value in self.identity.items()):
            raise ValueError(
                f"Wrong target or changed configuration for {self.name}. Rebuild from sources."
            )

    def paths(self):
        for folder in (self.sources, self.output):
            if folder.is_symlink():
                raise ValueError(f"Refusing symlinked project directory {folder}")
        return self


def load_project(
    path: str | Path,
    *,
    papers_dir: str | Path | None = None,
    output_dir: str | Path | None = None,
) -> Project:
    """Load a JSON project file.

    By default its directory owns this target's inputs (papers/) and outputs.
    papers_dir moves the publication inputs, for example to a shared cache.
    output_dir moves every generated product.
    """
    path = Path(path).expanduser().resolve()
    raw = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique_keys)
    project = project_from_mapping(raw, path.parent, papers_dir=papers_dir, output_dir=output_dir)
    if project.automatic and any(OLD_EPOCH in paper for paper in project.papers.values()):
        warnings.warn(
            f"{path} is from an earlier version. Phase zero is the earliest measurement, which may be "
            "an upper limit. Run process_paper again for any of its papers to use the first detection",
            stacklevel=2,
        )
    return project


def automatic_epoch(papers):
    """Phase zero from the epochs saved for the papers, and what it is based on."""
    old = [code for code, paper in papers.items() if OLD_EPOCH in paper]
    if old and any(key in paper for paper in papers.values() for key in EPOCHS if key != "text_mjd"):
        raise ValueError(
            f"{OLD_EPOCH} of {', '.join(old)} is from an earlier version and may be an upper limit. "
            "Run process_paper again for any paper of this target to update it"
        )
    labels = {OLD_EPOCH: "earliest measurement"} | EPOCHS if old else EPOCHS
    for key, label in labels.items():
        if values := [Decimal(paper[key]) for paper in papers.values() if key in paper]:
            return min(values), label
    # Every table of every paper has a doubtful title.
    raise ValueError(
        "No table can set phase zero reliably, and the LaTeX source gives no clear date. "
        "Supply reference_mjd"
    )


def project_from_mapping(raw, root, *, papers_dir=None, output_dir=None):
    """Validate an inferred or user-supplied description using the same rules."""
    sources = (Path(papers_dir).expanduser() if papers_dir is not None else root / "papers").resolve()
    workdir = (Path(output_dir).expanduser() if output_dir is not None else root).resolve()
    if workdir == PACKAGE or workdir.is_relative_to(PACKAGE):
        raise ValueError("Use a separate project directory for each target")
    if workdir.is_relative_to(sources) or (workdir / "photometry").resolve() == sources:
        raise ValueError("Keep generated products outside the publication inputs")
    target = raw.get("target", {})
    unknown = raw.keys() - {"target", "registry", "filters", "papers"}
    if unknown:
        raise ValueError(f"Unknown project settings {sorted(unknown)}")
    if not {"name", "reference_mjd", "mw_ebv"} <= target.keys():
        raise ValueError("Supply target name, reference_mjd and mw_ebv explicitly")
    unknown = target.keys() - {
        "name",
        "reference_mjd",
        "aliases",
        "mw_ebv",
        "rv",
        "pre_limit_days",
        "fit",
        "foreground_source",
    }
    if unknown:
        raise ValueError(f"Unknown target settings {sorted(unknown)}")
    name = target["name"].strip()
    aliases = target.get("aliases", [])
    if (
        not name
        or not isinstance(aliases, list)
        or not all(isinstance(a, str) and a.strip() for a in aliases)
    ):
        raise ValueError("Supply a target name and a list of nonempty aliases")
    names = frozenset(object_key(a) for a in [name, *aliases])
    papers = raw["papers"]
    if not isinstance(papers, dict) or not papers:
        raise ValueError("Configure at least one publication")
    reference = target["reference_mjd"]
    automatic = reference == "first"
    if automatic:
        try:
            reference, _ = automatic_epoch(papers)
        except (InvalidOperation, TypeError) as exc:
            raise ValueError("Invalid epoch, limit window or foreground settings") from exc
    try:
        t0 = Decimal(str(reference))
        days = Decimal(str(target.get("pre_limit_days", 0)))
        ebv, rv = float(target["mw_ebv"]), float(target.get("rv", 3.1))
    except (InvalidOperation, KeyError, TypeError, ValueError) as exc:
        raise ValueError("Invalid epoch, limit window or foreground settings") from exc
    fit = target.get("fit", False)
    if (
        not t0.is_finite()
        or not days.is_finite()
        or days < 0
        or not math.isfinite(ebv)
        or ebv < 0
        or not 2.3 <= rv <= 5.6
        or not isinstance(fit, bool)
    ):
        raise ValueError("Check reference_mjd, pre_limit_days, mw_ebv, G23 rv and boolean fit")
    if len({code.casefold() for code in papers}) != len(papers):
        raise ValueError("Publication IDs must be distinct even on case-insensitive filesystems")
    for code, paper in papers.items():
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9.&+_-]*", code) or not isinstance(paper, dict):
            raise ValueError(f"Invalid publication identifier or profile {code!r}")
        if "series" in paper or "common" in paper:
            raise ValueError(f"{code}: specify publication data under tables")
        for key in paper.get("resources", {}):
            if not key.startswith("source/"):
                raise ValueError("Download resources must be under source/")
        if "__" in code or "__" in paper.get("label", ""):
            raise ValueError("Double underscores are reserved for dataset IDs")
    registry = raw.get("registry", {})
    for fid, (kind, wave) in registry.items():
        if kind not in {"filtered", "unfiltered", "unknown", "nonstandard"}:
            raise ValueError(f"{fid}: invalid passband class")
        if kind == "filtered" and not (math.isfinite(float(wave)) and float(wave) > 0):
            raise ValueError(f"{fid}: supply a positive wavelength in Angstrom")
    digest = hashlib.sha256(json.dumps(raw, sort_keys=True, allow_nan=False).encode()).hexdigest()
    return Project(
        root,
        name,
        names,
        t0,
        ebv,
        rv,
        days,
        fit,
        papers,
        registry,
        raw.get("filters", {}),
        digest,
        sources,
        workdir,
        automatic,
    ).paths()


def target_folder(base, target):
    """Reuse the first spelling of a named project, including on case-sensitive disks."""
    if not isinstance(target, str) or not target.strip() or target.strip() in {".", ".."}:
        raise ValueError("Supply a nonempty target name")
    if re.search(r"[/\\\x00-\x1f]", target):
        raise ValueError("Use a target name without path separators or control characters")
    folder = base / target.strip()
    if base.is_dir() and not (folder / RECIPE).is_file():
        key = object_key(target)
        matches = [
            p for p in base.iterdir()
            if object_key(p.name) == key and not p.is_symlink() and (p / RECIPE).is_file()
        ]
        if len(matches) > 1:
            raise ValueError(f"Multiple project folders match {target!r} in {base}")
        if matches:
            folder = matches[0]
    return folder


def save_products(project, stage, config):
    """Publish only complete results. Restore previous files on a failed replacement."""
    from .download import encode_json, output

    root = project.workdir
    paths = [Path("photometry", f"{bib}.csv") for bib in project.papers]
    paths.extend(map(Path, ("master_photometry.csv", "calibration_audit.csv", "final_photometry.csv")))
    if config is not None:
        (stage / RECIPE).write_bytes(encode_json(config))
        paths.append(Path(RECIPE))
    project.output.mkdir(exist_ok=True)
    previous = stage / "products"
    for path in paths:
        destination = output(root / path, root)
        if destination.exists():
            (previous / path).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(destination, previous / path)
    written = []
    try:
        for path in paths:
            (stage / path).replace(root / path)
            written.append(path)
    except BaseException:
        for path in reversed(written):
            if (previous / path).exists():
                (previous / path).replace(root / path)
            else:
                (root / path).unlink()
        raise


def process(
    code, *, target, output_dir, reference_mjd, mw_ebv, mw_ext, host_ext, offline, refresh, report
):
    """Rebuild a single consistent project from the last successful paper mappings."""
    from . import download, finalize, tables

    download.check_bibcode(code)
    if {mw_ext, host_ext} - {None, "yes", "no", "unknown"}:
        raise ValueError("Use yes, no or unknown for mw_ext and host_ext")
    base = Path(output_dir).expanduser().resolve()
    named = target is not None
    root = target_folder(base, target) if named else base / code
    download.output(root / "papers", base)
    download.output(root / "photometry", base)
    if root.is_relative_to(PACKAGE):
        raise ValueError("Choose an output directory outside the installed package")
    recipe = download.output(root / RECIPE, base)
    config = {"target": {"reference_mjd": "first", "mw_ebv": 0}, "papers": {}}
    if recipe.exists():
        if not named:
            raise ValueError(f"{root} belongs to a named target. Use a different output_dir.")
        config = json.loads(recipe.read_text(encoding="utf8"), object_pairs_hook=unique_keys)
        # The epochs saved by an earlier version are updated below, so do not check them here.
        previous = project_from_mapping(
            {**config, "target": {**config["target"], "reference_mjd": 0}}, root
        )
        if not previous.matches(target):
            raise ValueError(f"{recipe} belongs to {previous.name!r}, not {target!r}")
        target = previous.name
    elif named:
        target = target.strip()
        if any((root / file).exists() for file in ("master_photometry.csv", "final_photometry.csv")):
            raise ValueError(f"Existing results without {recipe}. Restore it or change output_dir.")

    papers, settings = config["papers"], config["target"]
    existing = {p.stem for p in (root / "photometry").glob("*.csv")}
    unexpected = existing - (set(papers) if named else {code})
    if unexpected:
        raise ValueError(f"Unexpected files in {root / 'photometry'}: {sorted(unexpected)}")
    if code not in papers and code.casefold() in {bib.casefold() for bib in papers}:
        raise ValueError(f"Check the capitalization of {code}. A matching bibcode already exists.")
    if reference_mjd is not None:
        settings["reference_mjd"] = str(reference_mjd)
    if mw_ebv is not None:
        settings["mw_ebv"] = float(mw_ebv)
    action = "Replacing" if code in papers else "Adding"
    report(f"{action} {code} in {root}")
    root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        stage = Path(tmp)
        folder = download.output(root / "papers" / code, root)
        backup = stage / "previous"
        # A refresh can change the bytes pinned by the last successful extraction.
        if code in papers and folder.exists():
            shutil.copytree(folder, backup, symlinks=True)
        try:
            paper = download.fetch(
                code, base, folder=root.name, offline=offline, refresh=refresh, report=report
            )
            saved = papers.get(code, {})
            stated = {
                key: value or saved.get(key)
                for key, value in (("mw_ext", mw_ext), ("host_ext", host_ext))
                if value or saved.get(key)
            }
            settings["name"], papers[code] = tables.discover(
                paper, target=target, stated=stated, report=report
            )
            tables.update_epochs(config, root, report)
            project = project_from_mapping(config, root)
            epoch = automatic_epoch(papers)[1] if project.automatic else "specified"
            report(f"{project.name} | phase zero MJD {project.t0} ({epoch}), E(B-V) = {project.ebv:g}")
            report(f"Rebuilding {len(papers)} paper{'s' if len(papers) != 1 else ''} from local files")
            finalize.main(project=replace(project, workdir=stage), rebuild=True, report=report)
            save_products(project, stage, config if named else None)
        except BaseException as exc:
            if backup.exists():
                folder.rename(stage / "failed")
                backup.rename(folder)
            report(f"Stopped while processing {code} | {exc}")
            report("No output tables were replaced.")
            raise
    report(f"Per-paper CSVs {root / 'photometry'}")
    report(f"Master table   {root / 'master_photometry.csv'}")
    report(f"Audit          {root / 'calibration_audit.csv'}")
    report(f"Final table    {root / 'final_photometry.csv'}")
    return root / "final_photometry.csv"
