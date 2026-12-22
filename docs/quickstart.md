# Quick start

This page builds a light curve of SN 2023ixf from two papers. It needs an internet
connection the first time. Nothing here is specific to this supernova, so you can replace
the bibcodes and target with your own.

## 1. Process the papers

Save this as `two_papers.py` in any directory and run it with `python two_papers.py`:

```{literalinclude} examples/two_papers.py
:language: python
```

Each call adds one paper to the target. The second call rebuilds the final table with both.
You can add more papers later, from a different session, by running `process_paper` in the
same directory with the same `target`.

## 2. Read the log

Progress prints as it goes. These are the lines to look at, here from the first paper
(shortened):

```text
Inspecting tables for SN2023ixf | .../tables/index.csv
  Skipped source/external/apjlacf299f3/dbf3.txt | flux density requires an explicit Jy, mJy or uJy unit
  Left out of source/external/apjlacf299f2/post_phot.mrt | columns not read as photometry: drMag, absMag
  Found 721 measurements in source/external/apjlacf299f2/post_phot.mrt | MJD, Mag, no object column, assuming SN2023ixf
    Corrected for extinction | Milky Way no, host no | separate column drMag: Dereddened Magnitude ...
  Found 483 measurements in source/external/apjlacf299f2/pre_flux.mrt | ... | set aside in the master table: Table title is not about the supernova (pre flux)
SN2023ixf | phase zero MJD 60083.72719 (first detection), E(B-V) = 0
```

In this paper the package:

- used the apparent magnitudes, and left out the dereddened and absolute magnitudes;
- concluded that the apparent magnitudes are not corrected for extinction, since the table has the
  dereddened ones in a separate column;
- skipped a table of spectra, because its flux column has no flux density unit;
- set aside the pre-explosion fluxes. They are in the master table with a reason, but not in the
  final table.

Always check that the tables listed as `Found` are the ones you expected.

## 3. Look at the results

Everything is in a folder named after the target:

```text
SN2023ixf/
├── final_photometry.csv        the light curve
├── calibration_audit.csv       how each row was calibrated
├── master_photometry.csv       every extracted row, including rejected ones
├── transientdata.json          settings and table mappings for the next run
├── photometry/<bibcode>.csv    extracted rows of each paper
└── papers/<bibcode>/           downloaded files
```

One row of `final_photometry.csv` looks like this:

| Column | Value |
| --- | --- |
| `MJD` | 60095.13403 |
| `Magnitude`, `Magnitude Error` | 11.19, 0.028 |
| `Flux`, `Flux Error` | 121338.9, 3161.0 |
| `Filter`, `Telescope`, `Instrument` | V, LCO, unknown |
| `Upper Limit` | False |
| `bibcode` | 2023ApJ...955L...8H |
| `flag` | `ok` |
| `included` | True |

The paper gives V = 11.17 ± 0.02 in the Vega system. The package added 0.02 mag to convert
it to AB, and 0.02 mag in quadrature to the error for the uncertainty of that conversion. The
rows of the other paper have the flag `ext?`, because its table does not say whether the values are
already corrected for extinction. [Reading the results](guide/outputs.md) explains every column and flag.

## 4. Use the light curve

Use the rows with `included` equal to `True`, and treat upper limits separately. Rows with the filter
`Clear` (unfiltered) or `Unk` (unknown) are not calibrated, so leave them out unless you only need the times:

```python
import numpy as np
from astropy.table import Table

data = Table.read("SN2023ixf/final_photometry.csv")
data = data[data["included"] == "True"]
data = data[~np.isin(data["Filter"], ["Clear", "Unk"])]
limits = data["Upper Limit"] == "True"

detections = data[~limits]
print(detections["MJD", "Magnitude", "Magnitude Error", "Filter", "bibcode"])
```

Astropy reads the two True/False columns as text, which is why they are compared to `"True"`.

## 5. Set the epoch and extinction

By default, phase zero is the first detection of any paper, here MJD 60082.853, and no extinction
correction is applied. Set both when you know them:

```python
from transientdata import process_paper

process_paper(
    "2023ApJ...955L...8H",
    target="SN2023ixf",
    reference_mjd=60082.75,  # exclude measurements before this date
    mw_ebv=0.0077,           # Milky Way E(B-V), used to correct all papers
    offline=True,            # reuse the files already downloaded
)
```

Both settings apply to all papers of the target and are remembered in later calls. Read
[about extinction](guide/calibration.md#extinction) before setting `mw_ebv`, since some papers
publish magnitudes that are already corrected. You can say so with `mw_ext` and `host_ext`.
