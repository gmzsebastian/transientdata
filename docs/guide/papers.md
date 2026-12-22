# Papers and targets

`process_paper` is the main function. It downloads a paper, finds its photometry, and rebuilds the
light curve.

## Build up a target

Give the same `target` for every paper that belongs to one light curve:

```python
from transientdata import process_paper

process_paper("2023ApJ...955L...8H", target="SN2023ixf")
process_paper("2023ApJ...953L..16H", target="SN2023ixf")
```

- Results go to a folder named after the target, inside `output_dir` (the current directory by
  default). Case and spaces are ignored when looking for an existing folder, so `sn 2023IXF` finds
  `SN2023ixf`.
- Processing a paper again replaces its contribution. The other papers are read from local files.
- If a paper fails, the output tables from the last successful run stay as they were.
- Process one paper at a time for each target. Do not run two scripts on the same folder at once.

The target name also selects the object in tables that list several. It has to match the name in the
table, ignoring case and spaces. `SN2023ixf` matches `SN 2023ixf`, but not `2023ixf`. A table with no
object column is assumed to be about your target, and the log says so.

### State the extinction treatment of a paper

If you know whether a paper's values are already corrected for Milky Way or host extinction, say so:

```python
process_paper(bibcode, target="SN2023ixf", mw_ext="yes", host_ext="no")
```

Each can be `"yes"`, `"no"` or `"unknown"`. They apply only to this paper, take priority over what its tables say, and are
remembered when it is processed again. See [extinction](calibration.md#extinction) for the effect.

### Without a target

`process_paper(bibcode)` treats the paper on its own and writes to a folder named after the bibcode.
The target name is taken from the table, or from the paper's title. If a table has several objects,
the package stops and lists them so you can choose one. These runs do not save a `transientdata.json`.

## Where the data come from

The bibcode is resolved to a DOI and an arXiv number, using ADS if you set a
[token](../installation.md#ads-token-recommended), and SIMBAD and Semantic Scholar if not.
Then the package looks in three places:

1. **arXiv.** The LaTeX source, with its tables and ancillary files.
2. **The journal.** Supplementary data linked from the article page. For AAS journals, if the page
   gives no usable links, it also tries the usual addresses of the machine-readable tables. These are
   guesses, so a failure does not mean that a table is missing.
3. **Zenodo.** Records linked from the paper, if the file names suggest tables or photometry.

PDFs, images, FITS files, spectra and models are skipped. Files above 64 MB are refused. Downloaded
code is never run.

If the same table is in the journal and on arXiv, it is read only once and the journal version is used.

## The cache

Downloads are kept in `papers/<bibcode>/` with their SHA-256 hashes, and are reused if they have not
changed.

| Option | Effect |
| --- | --- |
| default | Reuse verified files and download what is missing |
| `offline=True` | Use local files only |
| `refresh=True` | Download again. If a source is unavailable, the verified copy is used |

Inside each paper's folder:

| File | Contents |
| --- | --- |
| `source/` | Downloaded and unpacked files |
| `tables/index.csv` | Every table that was found |
| `tables/` | Tables taken from LaTeX, HTML and machine-readable files |
| `metadata.json` | Title, DOI and arXiv number |
| `manifest.json` | Address, date and hash of every file, and what failed or was skipped |
| `source_checks.json` | Summary of the download |

(add-a-table-by-hand)=
## Add a table by hand

Some publishers block automatic downloads. In that case, download the table with your browser and put
it in:

```text
<target>/papers/<bibcode>/source/manual/
```

Create the folder if it does not exist, then run the same `process_paper` call again. The accepted
extensions are `.csv`, `.tsv`, `.txt`, `.mrt`, `.dat`, `.ecsv`, `.ascii`, `.phot` and `.cat`. Unpack
archives first, and save Excel sheets as CSV. Only add tables that are missing, since a second version
of the same table in a different format would be counted twice.

## Follow or silence the log

Progress prints by default. Use `verbose=False` to turn it off. Errors are still raised.
