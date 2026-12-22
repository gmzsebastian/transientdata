# Reading the results

| File | Contents |
| --- | --- |
| `final_photometry.csv` | The calibrated light curve |
| `calibration_audit.csv` | How each row of the final table was calibrated, in the same order |
| `master_photometry.csv` | Every extracted row from all papers, including rejected ones |
| `photometry/<bibcode>.csv` | The extracted rows of one paper |
| `transientdata.json` | Target settings and table mappings, used by the next run |

The CSVs are written again on every successful run, so do not edit them. Keep `transientdata.json` and `papers/`
together, since both are needed to add another paper.

## Final table

| Column | Meaning |
| --- | --- |
| `MJD` | Time of the observation |
| `Magnitude` | AB magnitude, or the published magnitude for uncalibrated rows |
| `Magnitude Error` | Published error with the calibration terms added. Empty for upper limits |
| `Flux`, `Flux Error` | Flux density in µJy. Empty for uncalibrated rows |
| `Filter` | Filter name. `Clear` and `Unk` are not calibrated. Swift optical filters are `UVOT.U`, `UVOT.B` and `UVOT.V` |
| `Telescope`, `Instrument` | As published or taken from the filter label. `unknown` if not given |
| `Upper Limit` | `True` if the value is a limit |
| `bibcode` | Paper that published the measurement |
| `flag` | One or more [flags](#flags), joined by `\|` |
| `included` | `True` if the row passed calibration |

**Use the rows with `included` equal to `True`.** Before fitting, treat the rows with `Upper Limit`
equal to `True` separately, and leave out those with the filter `Clear` or `Unk`, which are not calibrated.

## Flags

### Included rows

| Flag | Meaning |
| --- | --- |
| `ok` | No concerns |
| `ext?` | The paper's extinction treatment is unknown. Common, since tables rarely state it. [State it](calibration.md#extinction) if you know it |
| `infer` | The magnitude system was not stated, and the usual one for the filter was used |
| `flux` | The paper gives a flux density |
| `limit` | Upper limit |
| `native` | Unfiltered or unknown filter. Published magnitude, for timing only |
| `natLim` | Upper limit in an unfiltered or unknown filter |
| `noisy` | Like `native`, with an error above 0.5 mag |
| `floor` | The printed error was zero, and 0.01 mag was used |

These flags mark an assumption that can matter, and are always shown. A row can have several, such as `sys?|cam?`.

| Flag | Meaning |
| --- | --- |
| `sys?` | Swift, HST or JWST magnitude without a stated system. AB was assumed |
| `sysFit` | Swift magnitude without a stated system. AB or Vega was chosen by [comparison](calibration.md#swift-magnitudes-without-a-system) |
| `cam?` | HST or JWST filter without a stated camera. Nominal values were used |
| `synth` | Synthetic photometry from observed spectra |
| `title?` | The table's title also mentions other data, such as the progenitor |
| `mwCor` | The authors already corrected the value for Milky Way extinction, so `mw_ebv` was not applied |
| `noSys` | `Y` magnitude without a stated system. Published magnitude, not calibrated |

Only one of the flags in the first table is shown, so `ext?` can hide `infer`. The audit has both facts in
`correction_state` and `system_basis`.

With the [optional comparison](calibration.md#optional-comparison-between-papers) there are also `check` (more than
0.6 mag from the model), `zp` (an offset was applied) and `dust` (a correction by the authors was inferred and
undone). In that mode, `sys?` and `sysFit` can also apply to other filters.

### Excluded rows

These rows have `included` equal to `False`.

| Flag | Reason |
| --- | --- |
| `err` | Missing or unusable error |
| `poor` | Magnitude error above 0.5 mag |
| `raw` | Not enough filter or magnitude information |
| `sys` | Unknown or unsupported magnitude system |
| `law` | An extinction correction cannot be applied or undone |
| `out`, `seq` | Outlier, or inconsistent sequence. Only with the optional comparison |

## Master table

The master table has the published values and where they came from. The most useful columns are:

| Column | Meaning |
| --- | --- |
| `selected` | `yes` if the row was passed on to calibration |
| `selection_reason` | Why a row was rejected, such as `Before reference epoch` |
| `warning` | Notes about the row |
| `mjd`, `phase_days` | Time, and days since phase zero (observer frame) |
| `time_pub`, `filter_pub`, `mag_pub`, `mag_err_pub`, `flux_pub` | Values exactly as published |
| `mag_sys`, `magsys_basis` | Magnitude system, and whether it was stated or assumed |
| `src_file`, `src_row`, `src_col` | File, data row and column of the measurement |
| `source_sha256` | Hash of that file |
| `row_id` | Unique name of the row, also in the audit |

## Trace a measurement

The final table and the audit have the same order. The audit's `row_id` leads to the master table, and from there to
the original file:

```python
from astropy.table import Table

# Settings
FOLDER = "SN2023ixf"
ROW = 995  # row of the final table, starting at 0

final = Table.read(f"{FOLDER}/final_photometry.csv")
audit = Table.read(f"{FOLDER}/calibration_audit.csv")
master = Table.read(f"{FOLDER}/master_photometry.csv")

source = master[master["row_id"] == audit["row_id"][ROW]][0]
print(final[ROW])
print(source["bibcode"], source["src_file"], "row", source["src_row"])
print("Published as", source["mag_pub"], source["mag_err_pub"], source["filter_pub"], source["mag_sys"])
```

For the example in the [quick start](../quickstart.md), this prints:

```text
2023ApJ...955L...8H source/external/apjlacf299f2/post_phot.mrt row 289
Published as 11.17 0.02 LCO_V Vega
```

## Calibration audit

| Column | Meaning |
| --- | --- |
| `row_number`, `row_id` | Position in the final table (from 1), and name in the master table |
| `filter_id`, `wavelength_A` | Filter and the wavelength used, in Å |
| `system`, `system_evidence` | Magnitude system used, and why |
| `native_mag`, `native_flux_uJy` | Published value |
| `ab_minus_native` | Offset added to convert to AB |
| `restoration_mag` | Extinction added back to undo the paper's correction |
| `foreground_mag` | Milky Way extinction subtracted |
| `correction_state` | `as_published`, `restored`, `corrected` (by the authors), `uncertain`, `inferred` or `native` |
| `mw_ext`, `host_ext` | Whether the published value was corrected for Milky Way and host extinction: `yes`, `no` or `unknown` |
| `extinction_evidence` | The words in the table that decided it, or that you stated it |
| `added_sigma_mag` | Error added in quadrature |
| `timing_error_days` | Error of the time, if known |
| `limit_sigma` | Significance of an upper limit, if known |

The other columns describe the Swift system test (`system_check`, `system_test`, `residual_if_ab_mag` and others) and
the optional comparison (`offset_mag`, `gp_mag`, `residual_mag` and others).
