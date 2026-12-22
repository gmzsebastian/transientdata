# How tables are read

`process_paper` recognizes common table layouts by their column names. This page describes what it
looks for, so you can tell why a table was read, skipped or set aside. If a table does not fit, you can
[describe it yourself](projects.md).

## Formats

- CSV, TSV and tables separated by spaces
- AAS machine-readable tables (with a byte-by-byte description)
- HTML tables in the journal page
- AAS LaTeX tables (`\startdata` with `\colhead` headers)

Excel files are downloaded but not read. Save them as CSV and
[add them by hand](papers.md#add-a-table-by-hand).

## Columns

A table needs a time column and either magnitudes or flux densities. Names are compared without
case or punctuation, and have to match in full. For example, `absMag` and `drMag` are not read as
apparent magnitudes. The log lists them as left out.

| Quantity | Examples of accepted names |
| --- | --- |
| Time | `MJD`, `JD`, `HJD`, `BJD`, `Date`, `UT Date`, `date-obs` |
| Magnitude | `mag`, `magnitude`, `Apparent Mag`, `m`, `ABmag`, `VegaMag` |
| Magnitude error | `e_mag`, `mag_err`, `dmag`, `sigma_mag`, `error` |
| Flux density | `flux`, `flux density`, `Fnu`, with a unit |
| Filter | `filter`, `band`, `passband`, `filt` |
| Magnitude system | `magsys`, `system`, `zpsys` |
| Upper limit | `l_mag`, `limit`, `upper limit`, `UL` |
| Object | `object`, `target`, `SN`, `name` |
| Telescope and instrument | `telescope`, `tel`, `observatory`, `instrument`, `camera` |
| Observation ID | `obsid`, `observation ID`, `expid` |

If a table has both magnitudes and fluxes, the magnitudes are used.

**One column per filter** also works, with headings such as `g`, `gmag`, `UVW1` or `F814W` and errors in
`e_g`, `g_err` or similar.

**Flux densities** need a unit of Jy, mJy or µJy, in the column name or in the table's description. Other
fluxes are skipped, which also keeps out tables of spectra.

**Errors in the same cell** are read when they are clear, such as `15.02 ± 0.03` or `15.02(0.03)`.
`15.02(3)` stops the run with an error, because the 3 may refer to the last digits.

**Upper limits** can be marked with `>` before a magnitude, `<` before a flux, or a limit column.

**Extinction.** The package looks for an explicit statement that the values are, or are not, corrected for Milky Way or host
extinction. It reads the description of the column, the caption, the table notes and the comments above the header. If the
table has a separate dereddened column, the apparent magnitudes are taken as not corrected. The main text of the paper is not
used. The log and the audit give the words that decided it.

## Times

All times are converted to MJD.

| Published | Conversion |
| --- | --- |
| MJD | Used as printed |
| JD | JD − 2400000.5 |
| HJD, BJD | Same as JD, with no light-travel correction. The audit gives the possible error, about 0.006 to 0.007 days |
| `2023-05-19.25` | Decimal day |
| `2023-05-19T06:00:00` | Date and time |
| `2023-05-19` | Noon, with an error of half a day |

Shifted dates, such as JD − 2450000, are not guessed. A table that only gives phases needs a
[project file](projects.md), where you supply the epoch and redshift.

## Filters

A filter label can include the telescope, as in `LCO_V`, `ZTF_g` or `Swift_U`.

- **Recognized:** `u g r i z y`, `U B V R I`, `Y J H K Ks`, ATLAS `c` and `o`, Swift `UVW2 UVM2 UVW1 U B V`,
  WISE `W1 W2`, and most HST and JWST imaging filters. The [filter reference](../reference/filters.md)
  has the full list.
- **Other names:** `up gp rp ip` are read as `u g r i`, and `zs` as `z`, also with a telescope as in `LCO_gp`. Case
  matters, so the Gaia filters `RP`, `BP` and `G` do not match. If the table also has a `bp` filter, `rp` alone is not read
  as `r`. The published label stays in the master table and the audit.
- **`Y`** is published in both AB and Vega. It is only calibrated if the table gives the system. If not, the row keeps its
  published magnitude, with the `Filter` `Unk` and the flag `noSys`.
- **Not recognized:** any other label, such as `Halpha`, `K'` or `2MASS_K`. These rows are kept with
  their published magnitude, but not calibrated. Their `Filter` is `Unk`.
- **Unfiltered:** `open`, `clear` and `unfiltered` are also kept without calibration. Their `Filter` is
  `Clear`.

:::{warning}
`W1` and `W2` alone are read as WISE (3.4 and 4.6 µm). They are read as Swift `UVW1` and `UVW2` only if the
label, telescope or instrument mentions Swift or UVOT. Check this when a paper abbreviates the Swift filters.
:::

In tables with one column per filter, the headings `up`, `gp`, `rp`, `ip`, `zs` and `zp` are not read, since `rp` can be Gaia
and `zp` a zero point. A heading `K` or `Y` needs an error column, or a name such as `Kmag`. The log lists `gp`, `rp`, `ip` and
similar columns that were left out. Describe them in a [project file](projects.md) if you need them.

HST and JWST cameras can share a filter name. The camera is taken from the table, or from its caption. If
neither gives it, nominal values are used and the row is flagged `cam?`.

## Tables about something else

Papers often include tables of comparison stars, progenitor photometry or models. The package looks at the
file name, caption and notes.

| The title mentions | What happens |
| --- | --- |
| Only the progenitor, pre-explosion data, the host or comparison stars | Set aside: in the master table with a reason, not in the final table |
| Both the supernova and one of the above | Kept, and flagged `title?` |
| Synthetic photometry from observed spectra | Kept, and flagged `synth` |
| Models, or synthetic photometry of unclear origin | Set aside |

If a column separates the supernova from the other rows, only the supernova rows are used.

## Repeated tables and rows

Within one paper, identical files and copies of the same machine-readable table are read once. A row with
the same observation ID and values as an earlier one is linked to it and excluded.

:::{important}
Between papers, **nothing is removed**. If two papers publish the same observation, both rows are in the final
table. Look for this before fitting a light curve, especially when papers share a survey or a telescope network.
:::
