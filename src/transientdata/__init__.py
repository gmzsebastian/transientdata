"""Download and calibrate published transient photometry by ADS bibcode."""

from .project import Project, load_project

__version__ = "0.2.0"

__all__ = [
    "Project",
    "__version__",
    "check_photometry",
    "combine_photometry",
    "download_papers",
    "extract_photometry",
    "finalize_photometry",
    "load_project",
    "process_paper",
    "run_pipeline",
]


def process_paper(
    bibcode, *, target=None, output_dir=".", reference_mjd=None, mw_ebv=None,
    mw_ext=None, host_ext=None, offline=False, refresh=False, verbose=True,
):
    """Add or replace one paper and return the absolute path to final_photometry.csv.

    A named target shares one folder across calls under output_dir. Without
    target, process the paper independently in its own bibcode folder.
    A target remembers explicit reference_mjd and mw_ebv values. Initially
    use the first detection across papers and no additional extinction. Upper limits
    and non-significant fluxes before the first detection are kept.
    Use mw_ext and host_ext to state whether this paper's values are already corrected for
    Milky Way and host extinction, with "yes", "no" or "unknown". They take priority over
    what the tables say, and a target remembers them for this paper.
    Set verbose=False to suppress progress messages.
    """
    from .project import process

    def report(message):
        if verbose:
            print(message, flush=True)

    return process(
        bibcode, target=target, output_dir=output_dir, reference_mjd=reference_mjd,
        mw_ebv=mw_ebv, mw_ext=mw_ext, host_ext=host_ext, offline=offline, refresh=refresh, report=report,
    )


def download_papers(project, bibcode=None, *, offline=False, refresh=False, use_cache=True):
    """Fetch one or more publications into a configured project's papers directory."""
    from . import download

    return download.main(
        bibcode, project=project, offline=offline, refresh=refresh, use_cache=use_cache
    )


def extract_photometry(project, bibcode=None):
    """Write one CSV per publication to the photometry directory."""
    from . import extract

    return extract.main(bibcode, project=project)


def check_photometry(project, *, individual=False):
    """Compare extracted rows with the original tables."""
    from . import check

    return check.main(project=project, check_individual=individual)


def combine_photometry(project):
    """Merge the per-publication CSVs into master_photometry.csv."""
    from . import combine

    return combine.main(project=project)


def finalize_photometry(project, *, rebuild=False):
    """Calibrate the master into final_photometry.csv and calibration_audit.csv."""
    from . import finalize

    return finalize.main(project=project, rebuild=rebuild)


def run_pipeline(project):
    """Run every offline stage from local publication files to the final products."""
    return finalize_photometry(project, rebuild=True)
