# Project file reference

A project file is a JSON file with up to four sections: `target`, `papers`, `registry` and `filters`. The first two are
required. Repeated settings are errors, and so are unknown ones, except directly under a paper, where they are ignored. Check the
spelling there. See [project files](../guide/projects.md) for an introduction.

## `target`

| Setting | Required | Meaning |
| --- | --- | --- |
| `name` | yes | Name of the object |
| `reference_mjd` | yes | Phase zero. Earlier measurements are excluded |
| `mw_ebv` | yes | Milky Way E(B−V). Use 0 for no correction |
| `aliases` | | List of other names used in the tables |
| `rv` | | R<sub>V</sub> of the extinction law, from 2.3 to 5.6. Default 3.1 |
| `pre_limit_days` | | Keep upper limits up to this many days before phase zero. Default 0 |
| `fit` | | Turn on the [comparison between papers](../guide/calibration.md#optional-comparison-between-papers). Default `false` |
| `foreground_source` | | Free text, for the origin of `mw_ebv` |

The files written by `process_paper` can have `"reference_mjd": "first"`. This uses the epochs that it
[saved for each paper](#settings-written-by-process_paper). Upper limits and non-significant fluxes before phase zero are then
kept, whatever the value of `pre_limit_days`.

Write a decimal number as text, such as `"59000.25"`, to keep its digits exactly.

`process_paper` keeps `rv`, `pre_limit_days` and `fit` if you add them to `transientdata.json`. It does not use
`aliases` to choose the object in a table. For that, give it the name used in the table.

## `registry`

Defines the filters. Each entry is an ID and a list with the type and the effective wavelength in Å:

```json
"registry": {
  "SLOAN/SDSS.g": ["filtered", "4671.8"],
  "Example/clear": ["unfiltered", ""]
}
```

| Type | Use |
| --- | --- |
| `filtered` | Normal filters. These are calibrated |
| `unfiltered` | No filter. Published magnitudes are kept for timing |
| `unknown`, `nonstandard` | Also kept without calibration |

The ID can be any text, with two exceptions. IDs that start with `Swift/UVOT` use the Swift Vega offsets, and IDs such as
`HST/WFC3_UVIS.F814W` use the [HST and JWST values](filters.md#hst-and-jwst).

## `filters`

Says what each label in the tables means:

```json
"filters": {
  "g": ["g", "SLOAN/SDSS.g", "AB"],
  "zs": ["z", "PS1.z", "AB"]
}
```

The list has the name for the final table, the ID in `registry`, and the magnitude system: `AB`, `Vega` or `unknown`,
and `ST` for HST and JWST. For Vega magnitudes, the name has to be one with a [known offset](filters.md#ground-based-and-wise).
If it is not, the rows are excluded with the flag `sys`.

## `papers`

One entry per paper. The key is the name of its folder in `papers/`. Use the ADS bibcode if you want to download it. All of
these settings are optional, except that `tables` is needed to extract any photometry.

| Setting | Meaning |
| --- | --- |
| `tables` | The tables to read, described below |
| `label` | Short name, used in the row IDs. It cannot contain a double underscore |
| `title`, `doi`, `arxiv_id`, `version` | Identify the paper. `doi` and `arxiv_id` replace the online lookup, and `version` pins the arXiv version |
| `resources` | Files to download, as `{"source/name.csv": "https://..."}` |
| `zenodo` | List of Zenodo record numbers to use, in place of those found in the paper |

### Tables

`tables` has one entry per table, with a name of your choice. Every table needs:

| Setting | Meaning |
| --- | --- |
| `src_file` | File, relative to the paper's folder |
| `columns` | The column of each quantity, as `{"mag": "m_obs"}` |
| `time_type` | `MJD`, `JD`, `HJD`, `BJD`, `UT_date`, `UT_datetime`, `UT_decimal_day` or `phase` |
| `single_object` | `true` if the table has no object column |
| `filter` | The filter label, if the table has no filter column |

The quantities allowed in `columns` are `time`, `object`, `filter`, `mag`, `mag_err`, `flux`, `flux_err`, `limit`,
`telescope`, `instrument`, `system` and `observation_id`. Map `time`, and either `mag` or `flux`. For a table with one
column per filter, add one entry for each filter with the same `src_file`.

These are optional:

| Setting | Meaning |
| --- | --- |
| `format` | `csv`, `tsv`, `whitespace`, `tex` or `mrt`. Default from the extension |
| `header` | List of column names, if the file has none. Always needed for `tex` |
| `skip_rows` | Lines to skip at the start |
| `missing` | List of texts that mean no value. Default `["", "NA", "NaN", "nan", "--"]` |
| `where` | Use only rows with these exact values, as `{"source": "SN"}` |
| `carry_object` | `true` if the object name is only on the first row of each group |
| `filters` | Filter labels for this table only |
| `flux_unit` | `Jy`, `mJy` or `uJy`. Required for fluxes |
| `system` | Magnitude system of the whole table, in place of the one in `filters` |
| `telescope`, `instrument` | For the whole table |
| `limit_sigma` | Significance of the upper limits |
| `mw_ext`, `host_ext` | Whether the values were corrected for Milky Way or host extinction: `yes`, `no` or `unknown` (default) |
| `extinction_mag` | The correction made by the authors, in mag for each filter label, so that it can be undone |
| `synthetic` | `true` for synthetic photometry |
| `sha256` | Expected hash of the file |
| `src_locator` | Free text, such as `"Table 3"` |

### Phases

With `"time_type": "phase"`, also give `time_zero_mjd` and `phase_frame`, which is `observer` or `rest`. Rest-frame phases
need the `redshift`, and are converted with MJD = `time_zero_mjd` + (1 + z) × phase.

### Extinction corrected by the authors

If a table only gives corrected magnitudes, state it and give the values that were subtracted. The package adds them back
before applying its own Milky Way correction:

```json
"mw_ext": "yes",
"host_ext": "no",
"extinction_mag": {"g": 0.091, "r": 0.063}
```

The values cover all of the corrections marked `yes`. If they are missing, the rows are excluded with the flag `law`,
because the observed magnitude cannot be recovered. The exception is a table corrected for the Milky Way and not for the host,
when `mw_ebv` is above 0. Its values are used as published, with the flag `mwCor`.

### Settings written by `process_paper`

`transientdata.json` has a few more. `auto` turns on the automatic reading of filter names, in place of `registry` and
`filters`. `caption`, `row_label`, `set_aside`, `title_warning` and `keep_early_limits` record what was decided from a
[table's title](../guide/tables.md#tables-about-something-else). For example, delete `set_aside` to use a table that was
wrongly set aside. `extinction_evidence` has the words that decided `mw_ext` and `host_ext`.

Each paper also has the epochs used by an automatic phase zero. Only one of the first two is present:

| Setting | Meaning |
| --- | --- |
| `first_detection_mjd` | First detection |
| `first_limit_mjd` | Earliest measurement, in a paper without detections. Used only if no paper has a detection |
| `text_mjd`, `text_source` | Date stated in the LaTeX, when every table has a doubtful title |
| `mw_ext`, `host_ext` | What you stated in `process_paper`. Delete them to use what the tables say again |

Earlier versions saved `first_mjd`, the earliest measurement, which could be an upper limit. `process_paper` replaces it
in all papers the next time it runs. A file that mixes it with the new settings is refused.
