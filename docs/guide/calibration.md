# Calibration

The final table gives AB magnitudes and flux densities in µJy. This page describes each step and what
the package assumes. `calibration_audit.csv` lists the values used for every row.

The calibrated magnitude is

$$
m_\mathrm{AB} = m_\mathrm{published} + (\mathrm{AB} - \mathrm{published\ system}) + A_\mathrm{restored} - A_\mathrm{MW}
$$

where $A_\mathrm{restored}$ undoes a correction made by the authors, and $A_\mathrm{MW}$ is the Milky Way
extinction. Both are zero by default. Flux densities follow from the AB zero point of 3631 Jy.

## Phase zero

Phase zero, `reference_mjd`, sets which rows are used. Measurements before it are rejected, and remain
in the master table.

By default it is the earliest measurement of any paper. **This can be an upper limit**, as for SN 2023ixf, where
the two papers of the [quick start](../quickstart.md) give MJD 60081.316, a non-detection from ZTF. If you know the
explosion date, set it:

```python
process_paper(bibcode, target="SN2023ixf", reference_mjd=60082.75)
```

The value is remembered. Use `reference_mjd="first"` to go back to the default.

Tables with a doubtful title never set phase zero. If a target has no other tables, the package looks for one
clear explosion date in the paper's LaTeX, and prints the sentence that it used. If there is none, it asks you for
`reference_mjd`.

## Magnitude systems

If the paper states the system, that is always used. If not:

| Filters | Assumed system |
| --- | --- |
| `u g r i z y`, ATLAS `c o` | AB |
| `U B V R I`, `J H Ks`, WISE `W1 W2` | Vega |
| Swift UVOT | AB or Vega, [chosen by comparison](#swift-magnitudes-without-a-system) |
| HST and JWST | AB, flagged `sys?` |

Vega and ST magnitudes are converted with one fixed offset per filter, listed in the
[filter reference](../reference/filters.md). ST is supported for HST and JWST only. The package adds in quadrature
0.02 mag to the error of Vega magnitudes, and at least 0.03 mag when the system was not stated.

The `Filter` column has short names, so the photometry of a `V` filter from two telescopes is placed together.
There is no color correction between them.

### Swift magnitudes without a system

For the Swift UV filters, AB and Vega differ by 1.0 to 1.7 mag, and papers do not always say which one they use. The
package tests each table against other data, in this order:

1. the same Swift filter in another paper;
2. filters at nearby wavelengths;
3. a color limit: read as AB, the source must not be bluer than hot thermal emission can be.

If the evidence is clear, that system is used and the rows are flagged `sysFit`. If not, AB is assumed and they are
flagged `sys?`. The log explains each choice:

```text
Magnitude system | 2023ApJ...953L..16H .../dbf2.txt | Swift, 13 rows without a system | Vega from thermal limit,
3 of 3 comparisons: UVM2 - UVOT.V = -2.48 as AB, bluer than the thermal limit -1.93; ...
```

This is repeated each time you add a paper, so an earlier choice can change. The log says when it does.

## Extinction

No correction is applied by default. Set `mw_ebv` to the Milky Way E(B−V) of your target to correct every filtered
measurement, using the G23 extinction law with R<sub>V</sub> = 3.1 at the wavelength of each filter:

```python
process_paper(bibcode, target="SN2023ixf", mw_ebv=0.0077)
```

The value is remembered. Use `mw_ebv=0` to turn it off.

:::{warning}
The package does not know whether published magnitudes were already corrected. It treats them as uncorrected
and flags them `ext?`. If the authors did correct them, `mw_ebv` would correct them twice. Check each paper before
setting it.
:::

For rows flagged `ext?`, the size of the possible correction is also added in quadrature to the magnitude error.
Once you have checked a paper, you can [say so in the project file](projects.md#correct-an-automatic-mapping), and the
flag and the extra error go away.

Host extinction is never corrected.

## Errors

The errors in the final table can be larger than the published ones, because of the terms above. The audit gives the
added part as `added_sigma_mag`.

- A detection without an error is rejected (`err`).
- A printed error of zero becomes 0.01 mag (`floor`).
- A magnitude error above 0.5 mag is rejected (`poor`).
- Upper limits have no error. Their `Magnitude` and `Flux` are the value of the limit.

Fluxes keep their sign. A negative flux has no magnitude, but remains in the table.

(fitted-checks)=
## Optional comparison between papers

A target can also use `"fit": true` in its [settings](../reference/project-file.md#target). The package then compares
measurements at similar times and wavelengths with a Gaussian process. It can reject outliers (`out`), reject a
sequence that disagrees with the others (`seq`), and apply small offsets that are supported by several nights (`zp`,
`dust`).

This is off by default, because it changes the data based on a model. It works best with many papers and good
coverage. For a target made with `process_paper`, add `"fit": true` to the `target` section of
`transientdata.json`. Look at the rejected rows before using the result.
