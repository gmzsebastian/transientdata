# Development

## Run the tests

From the repository root:

```sh
python -m pip install -e ".[test]"
python -m pytest
```

The tests use synthetic data and simulated journal responses, so they need no downloads.

## Build the documentation

```sh
python -m pip install -r docs/requirements.txt
python -m sphinx -W docs docs/_build/html
```

Then open `docs/_build/html/index.html` in a browser. `-W` turns warnings, such as a broken link
between pages, into errors. Read the Docs uses the same setting, configured in `.readthedocs.yaml`.

The pages are Markdown files. The [function reference](reference/api.md) reads the docstrings
from the code, so install the package first.

## Code layout

| Module | Role |
| --- | --- |
| `__init__.py` | Public functions |
| `project.py` | Settings, validation, folders, and the steps behind `process_paper` |
| `download.py` | Paper lookup, downloads, cache and manifest |
| `tables.py` | Finding and reading tables |
| `extract.py` | Converting published values and writing one CSV per paper |
| `extinction.py` | What a table says about its extinction correction |
| `metadata.py`, `space.py` | Filter names, wavelengths and magnitude systems |
| `check.py` | Comparing the extracted rows with the original files |
| `combine.py` | Master table |
| `finalize.py` | Calibration, final table and audit |

## Report a problem

Open an [issue](https://github.com/gmzsebastian/transientdata/issues) with the bibcode, the target,
the package version and the printed log. For a table that was not read, include its first few lines.
