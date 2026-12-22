# Examples

Each example is a standalone script. Edit the settings at the top and run it with
`python script.py`. The files are in
[`docs/examples`](https://github.com/gmzsebastian/transientdata/tree/main/docs/examples).

## Combine two papers

```{literalinclude} examples/two_papers.py
:language: python
```

## Plot a light curve

This script plots the result of the previous one. It needs `matplotlib`. Open triangles are upper limits.

```{literalinclude} examples/plot_light_curve.py
:language: python
```

```{image} _static/light_curve.png
:alt: Light curve of SN 2023ixf in six filters, from two papers
:width: 100%
```

## Use a table you already have

If you have a table on disk, put it in the paper's `source/manual` folder. The bibcode has to
have the 19-character ADS format, but with `offline=True` it is not looked up. The target and
bibcode here are placeholders.

```{literalinclude} examples/own_table.py
:language: python
```

A table like this one is enough:

```text
MJD,filter,mag,mag_err,limit
59000.10,g,20.5,,1
59001.10,g,18.21,0.03,0
59001.11,r,18.40,0.04,0
```

## Run a project file

The repository includes a small synthetic project in `tests/data`, with two invented papers. Run this
from the repository root to try a [project file](guide/projects.md) without downloading anything.

```{literalinclude} examples/run_project.py
:language: python
```

## Count measurements by paper

This also gives you the list of papers to [cite](citing.md).

```python
from collections import Counter

from astropy.table import Table

# Settings
TABLE = "SN2023ixf/final_photometry.csv"

data = Table.read(TABLE)
data = data[data["included"] == "True"]
for bibcode, number in Counter(data["bibcode"]).items():
    print(f"{bibcode}  {number} measurements")
```

## Find out why rows were rejected

```python
from collections import Counter

from astropy.table import Table

# Settings
FOLDER = "SN2023ixf"

# Rows rejected at selection are only in the master table
master = Table.read(f"{FOLDER}/master_photometry.csv")
print(Counter(master["selection_reason"][master["selected"] == "no"]))

# Rows rejected at calibration are in the final table, with included = False
final = Table.read(f"{FOLDER}/final_photometry.csv")
print(Counter(final["flag"][final["included"] == "False"]))
```
