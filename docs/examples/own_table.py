"""Build a light curve from a table you already have, without any download."""

import shutil
from pathlib import Path

from transientdata import process_paper

# Settings
TARGET = "SN 2099zz"
BIBCODE = "2099ApJ...999....1X"  # the paper that the table comes from
TABLE = "my_table.csv"  # needs a header, for example MJD,filter,mag,mag_err

folder = Path(TARGET) / "papers" / BIBCODE / "source" / "manual"
folder.mkdir(parents=True, exist_ok=True)
shutil.copy(TABLE, folder)

process_paper(BIBCODE, target=TARGET, offline=True)
