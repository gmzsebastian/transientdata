# transientdata

`transientdata` turns published papers into one calibrated light curve. Give it an
ADS bibcode and it downloads the paper's available data, finds the photometry
tables, converts them to AB magnitudes and flux densities, and writes a single
CSV. Every row can be traced back to the file and row it came from.

```python
from transientdata import process_paper

process_paper("2023ApJ...955L...8H", target="SN2023ixf")
process_paper("2023ApJ...953L..16H", target="SN2023ixf")
```

These two calls produce the light curve below. The package is not specific to any
object. SN 2023ixf is only the example used in these pages.

```{figure} _static/light_curve.png
:alt: Light curve of SN 2023ixf in six filters, from two papers
:width: 100%

Photometry of SN 2023ixf from [Hiramatsu et al. (2023)](https://ui.adsabs.harvard.edu/abs/2023ApJ...955L...8H)
and [Hosseinzadeh et al. (2023)](https://ui.adsabs.harvard.edu/abs/2023ApJ...953L..16H),
as combined by `transientdata`. The [script that makes this figure](examples.md#plot-a-light-curve)
is in the examples.
```

## What it does

1. **Download** journal supplements, arXiv source and linked Zenodo data.
2. **Extract** magnitudes, flux densities and upper limits from the tables it recognizes.
3. **Check** the extracted rows against the original files.
4. **Combine** all papers into a master table, including rejected rows and the reasons.
5. **Calibrate** the selected rows to AB magnitudes and µJy, with an audit of each correction.

## What it does not do

- It does not digitize plots, or read PDFs, images and FITS files.
- It does not remove observations that two papers both report. Both are kept, each with its bibcode.
- It does not correct for host extinction, and applies no Milky Way correction until you ask for one.
- It cannot replace reading the paper. When something had to be assumed, the row carries a
  [flag](guide/outputs.md#flags).

## Where to go next

- New here? Start with [installation](installation.md) and the [quick start](quickstart.md).
- Have a `final_photometry.csv` already? See [reading the results](guide/outputs.md).
- A paper did not work? See [troubleshooting](troubleshooting.md).
- Need full control of columns and filters? See [project files](guide/projects.md).

```{toctree}
:hidden:
:caption: Getting started

installation
quickstart
examples
```

```{toctree}
:hidden:
:caption: User guide

guide/papers
guide/tables
guide/calibration
guide/outputs
guide/projects
troubleshooting
```

```{toctree}
:hidden:
:caption: Reference

reference/api
reference/project-file
reference/filters
```

```{toctree}
:hidden:
:caption: About

citing
development
```
