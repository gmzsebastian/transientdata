# Functions

All of these can be imported directly from `transientdata`.

## Process a paper

```{eval-rst}
.. autofunction:: transientdata.process_paper
```

| Argument | Default | Meaning |
| --- | --- | --- |
| `bibcode` | | 19-character ADS bibcode |
| `target` | `None` | Name of the object. Papers with the same target are combined |
| `output_dir` | `"."` | Where to create the target's folder |
| `reference_mjd` | `None` | Phase zero in MJD, or `"first"` for the first detection. `None` keeps the saved value |
| `mw_ebv` | `None` | Milky Way E(B−V) to correct for. `None` keeps the saved value |
| `mw_ext` | `None` | Whether this paper is already corrected for Milky Way extinction: `"yes"`, `"no"` or `"unknown"`. `None` keeps the saved value, or else uses what the table says |
| `host_ext` | `None` | The same for host extinction |
| `offline` | `False` | Use local files only |
| `refresh` | `False` | Download again |
| `verbose` | `True` | Print progress |

Returns the path of `final_photometry.csv`.

## Work with a project file

These functions use a project returned by `load_project`. See [project files](../guide/projects.md).

```{eval-rst}
.. autofunction:: transientdata.load_project
.. autofunction:: transientdata.run_pipeline
.. autofunction:: transientdata.download_papers
.. autofunction:: transientdata.extract_photometry
.. autofunction:: transientdata.check_photometry
.. autofunction:: transientdata.combine_photometry
.. autofunction:: transientdata.finalize_photometry
```

`download_papers` and `extract_photometry` accept one bibcode, a list, or nothing for all the papers of the project. For
one bibcode they return a path, and otherwise a dictionary of paths by bibcode.

`check_photometry` returns a dictionary with the number of rows and checks, and raises `AssertionError` if anything
differs. `combine_photometry`, `finalize_photometry` and `run_pipeline` return the path of the file they write.

## The project object

```{eval-rst}
.. autoclass:: transientdata.Project()
```

Useful attributes of a loaded project are `name`, `t0` (phase zero), `ebv`, `papers`, `sources`, `workdir` and `output`
(the folder of the CSVs of each paper).
