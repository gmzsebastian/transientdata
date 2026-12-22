# transientdata

Download a paper's available data, extract transient photometry, and write a calibrated light curve.

## Quick start

Install once from the repository root with Python 3.11 or newer.

```sh
python -m pip install -e .
```

Start in any directory, including an empty one. Use the same target for each
paper that contributes to a light curve.

```python
from transientdata import process_paper

process_paper("2023ApJ...955L...8H", target="SN2023ixf")
csv_path = process_paper("2023ApJ...953L..16H", target="SN2023ixf")
```

Both calls return the absolute path to `SN2023ixf/final_photometry.csv`.
The second call rebuilds the master and final tables with both publications.
You can close Python between calls. Run the papers one at a time in the same
directory, or specify the same `output_dir` each time. Rerunning a bibcode
replaces that paper's contribution. Earlier papers are read from local files.

For an independent run, omit `target`. Then `process_paper(bibcode)` writes
to `<bibcode>/final_photometry.csv` as before. Use a 19-character ADS bibcode.

The downloader uses ADS when `ADS_TOKEN`
or `ADS_DEV_KEY` is set. It can also look up a DOI through SIMBAD without
a token. Available data depend on the publication and access to its sources.

## Following a run

Progress prints by default. It shows downloads and cache hits, tables found
or skipped, counts by filter, MJD coverage, upper limits, warnings, selection
and calibration rejections, and output paths. Use `verbose=False` to suppress
progress. Errors still raise exceptions.

If a download fails, check the reported URL. A possible AAS supplement URL
is a guess and may never have existed. If you obtain a missing table, unpack
it and put the CSV, TSV or machine-readable text file in the reported
`papers/<bibcode>/source/manual/` folder. Create the folder if needed. Then
rerun the same call, optionally with `offline=True`. Each file there is treated
as a source for that publication. Add only missing tables to avoid duplicate
photometry. Inspect `papers/<bibcode>/manifest.json` for download details and
`papers/<bibcode>/tables/index.csv` for the list of tables.

## Reading the result

Use rows with `included=True` for analysis. Times are MJD, calibrated magnitudes
are AB, and flux densities are in µJy. Check `Upper Limit` before fitting.
Unfiltered and unidentified passbands retain native magnitudes for timing only.

These flags mark values that rest on an assumption or that need separate treatment. A row can
have more than one, joined by `|`. The audit gives the evidence.

| Flag | Meaning |
| --- | --- |
| `sys?` | No magnitude system published for Swift, HST or JWST, and AB was assumed |
| `sysFit` | No system published for Swift, and AB or Vega was chosen by comparison with other data |
| `cam?` | HST or JWST filter without a stated camera, using nominal values |
| `synth` | Synthetic photometry from observed spectra, never used as a reference |
| `title?` | The table title also mentions other data, such as the progenitor |
| `mwCor` | Already corrected for Milky Way extinction by the authors, so `mw_ebv` was not applied |
| `noSys` | `Y` magnitude without a published system. It could be AB or Vega, so it is not calibrated |

The target folder contains the following files.

| File | Contents |
| --- | --- |
| `final_photometry.csv` | Selected measurements from all papers with calibration flags and `included` |
| `calibration_audit.csv` | Corrections and flags in final-table order |
| `master_photometry.csv` | All extracted rows, including selection rejections and their reasons, sorted by MJD |
| `photometry/<bibcode>.csv` | Original measurements, source references and selection decisions per paper |
| `transientdata.json` | Saved target settings, paper list and table mappings for the next run |

Keep `transientdata.json` and `papers/` together. The CSVs are regenerated
on each successful run. Identical copies of the same machine-readable table
within a paper are counted once. Observations reported by different papers
remain separate and retain their bibcodes.

## Optional settings

- The target also selects the object in multi-object tables. Matching ignores
  case and spaces. Check the spelling carefully. A single-object table without
  an object column is assigned to the supplied target.
- Pass `output_dir="..."` to place the target or bibcode folder elsewhere.
- Use `offline=True` to reuse cached downloads or `refresh=True` to fetch again.
- By default the first detection across all papers sets phase zero. Upper limits do
  not count, and neither do fluxes below 3 times their error. Both are kept if they
  are earlier. If no paper has a detection, the earliest measurement is used.
  Tables with a doubtful title, such as pre-explosion data, never set it. If a
  target has no other tables, the phase zero or explosion date stated in the
  paper's LaTeX is used.
  Set `reference_mjd` to fix that epoch and exclude earlier measurements.
  The default applies no additional foreground extinction correction.
  Use `mw_ebv` when an additional correction is appropriate. Both settings
  apply to the whole target and persist across calls. Set `reference_mjd="first"`
  to restore automatic phase zero or `mw_ebv=0` to turn off the extra correction.
- Use `mw_ext` and `host_ext` to state whether this paper's values are already corrected
  for Milky Way and host extinction, with `"yes"`, `"no"` or `"unknown"`. Without them, the
  package looks for an explicit statement in the table. If there is none, `mw_ebv`
  is applied and the log prints a warning. The values are remembered for that paper.

## Coverage

The downloader looks for journal supplements, arXiv sources, and linked
Zenodo data. It skips PDFs, images, and FITS files. The reader recognizes
common CSV, TSV, whitespace, AAS machine-readable, HTML, and simple AAS LaTeX
tables. It looks for absolute times (MJD, JD, HJD, BJD or dates), apparent
magnitudes, or flux densities with published units. HJD and BJD get no
light-travel correction, and the audit lists the resulting timing error. HST and
JWST filters use values from the SVO Filter Profile Service. Tables about
something other than the supernova, and model light curves, stay in the master
table with a reason. Review inferred filters and magnitude systems in the audit.
The reader does not digitize plots.

If detection fails, inspect the table index and download manifest. For
unusual column names, phase conventions, or custom filters, `load_project(path)`
and `run_pipeline(project)` still accept explicit project settings.

## License

[MIT](LICENSE.md)
