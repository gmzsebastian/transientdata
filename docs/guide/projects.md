# Project files

`process_paper` works out the table layout by itself. A project file lets you state it instead. Use one when:

- a table has unusual column names, or gives phases instead of dates;
- a filter is not recognized;
- you know the magnitude system, or the amount of an extinction correction, and the table does not say it.

To state only whether a paper is corrected for extinction, use the
[`mw_ext` and `host_ext` options](papers.md#state-the-extinction-treatment-of-a-paper) of `process_paper`.

There are two ways to start. You can correct what `process_paper` found, or write a file from scratch.

(correct-an-automatic-mapping)=
## Correct an automatic mapping

`transientdata.json`, in the target's folder, is a project file. Edit it and rebuild the light curve.

For example, a paper can publish magnitudes corrected for Milky Way extinction, and say how much was subtracted in each
filter. To undo the correction, find the table under `papers` and add three settings:

```json
"series1": {
  "mw_ext": "yes",
  "host_ext": "no",
  "extinction_mag": {"g": 0.091, "r": 0.063},
```

There has to be a value for each filter label in the table. The numbers here are only an example.

Leave the other settings of the table as they are. Then run:

```python
from transientdata import load_project, run_pipeline

run_pipeline(load_project("SN2023ixf/transientdata.json"))
```

Your changes are kept when you add other papers with `process_paper`. Calling `process_paper` again for the *same*
paper finds its tables from the beginning, and discards the changes to them. What you stated with `mw_ext` and `host_ext` in
`process_paper` is kept.

## Write a project from scratch

A project is a folder with a JSON file and the papers' tables:

```text
my_project/
├── project.json
└── papers/
    ├── demo_a/source/optical.csv
    └── demo_b/source/flux.tsv
```

This is the synthetic example in `tests/data`. It has a table of magnitudes in three filters, and one of fluxes:

```{literalinclude} ../../tests/data/project.json
:language: json
```

The parts are:

- **`target`**: name, phase zero and extinction. `aliases` are other names of the same object in the tables.
- **`registry`**: the filters, each with an ID of your choice, a type and a wavelength in Å.
- **`filters`**: what each label in the tables means, as `[name, registry ID, magnitude system]`.
- **`papers`**: the tables of each paper, and which column has which quantity.

The [project file reference](../reference/project-file.md) lists every setting.

Run it with:

```python
from transientdata import load_project, run_pipeline

project = load_project("my_project/project.json")
run_pipeline(project)
```

The results go next to the project file, or in `output_dir` if you give one to `load_project`. Use `papers_dir` if
the tables are elsewhere.

## Run one step at a time

`run_pipeline` is the same as these four calls:

```python
from transientdata import (
    check_photometry,
    combine_photometry,
    extract_photometry,
    finalize_photometry,
    load_project,
)

project = load_project("my_project/project.json")
extract_photometry(project)   # photometry/<paper>.csv
check_photometry(project)     # compare them with the original tables
combine_photometry(project)   # master_photometry.csv
finalize_photometry(project)  # final_photometry.csv and calibration_audit.csv
```

If you change the project file, run all the steps again. Files made with other settings are refused.

## Download papers for a project

A paper named by its bibcode can be downloaded before you describe its tables. Start with an empty entry:

```json
{
  "target": {"name": "SN2023ixf", "reference_mjd": 60082.75, "mw_ebv": 0},
  "papers": {"2023ApJ...955L...8H": {}}
}
```

```python
from transientdata import download_papers, load_project

project = load_project("my_project/project.json")
download_papers(project)
```

Look at `papers/<bibcode>/tables/index.csv` to choose the tables, and then add them to the project file.

:::{note}
Downloaded files are checked against `manifest.json`. If you change one, or add a file to a downloaded paper
yourself, the checks fail. To add a missing table, use `process_paper` with the
[`source/manual` folder](papers.md#add-a-table-by-hand), which records it in the manifest.
:::
