# Filter reference

These are the filters that `process_paper` recognizes, with the values used to calibrate them. For any other filter, or
to use a more precise wavelength, define it in a [project file](project-file.md#registry).

The wavelengths are approximate centers, used to calculate the Milky Way extinction and to compare filters. The conversion
to AB does not depend on them, except for ST magnitudes.

## Ground-based and WISE

One set of values is used for every telescope. AB − Vega is added to Vega magnitudes. A dash means that the package has no
Vega offset for the filter, so magnitudes stated as Vega are excluded with the flag `sys`.

| Filter | Wavelength (Å) | Assumed system | AB − Vega (mag) |
| --- | --- | --- | --- |
| `u` | 3551 | AB | — |
| `g` | 4686 | AB | — |
| `r` | 6165 | AB | — |
| `i` | 7481 | AB | — |
| `z` | 8931 | AB | — |
| `y` | 9620 | AB | — |
| `U` | 3650 | Vega | 0.79 |
| `B` | 4450 | Vega | −0.09 |
| `V` | 5510 | Vega | 0.02 |
| `R` | 6580 | Vega | 0.21 |
| `I` | 8060 | Vega | 0.45 |
| `Y` | 10305 | None | 0.634 |
| `J` | 12350 | Vega | 0.91 |
| `H` | 16620 | Vega | 1.39 |
| `K` | 22010 | Vega | 1.900 |
| `Ks` | 21590 | Vega | 1.85 |
| `W1` | 33526 | Vega | 2.699 |
| `W2` | 46028 | Vega | 3.339 |
| `c` | 5330 | AB | — |
| `o` | 6790 | AB | — |

`Rc`, `Ic` and `K_s` are read as `R`, `I` and `Ks`. `cyan` and `orange` are read as `c` and `o`. Primes are ignored, so
`g'` is read as `g`. In a filter column, `up`, `gp`, `rp` and `ip` are read as `u`, `g`, `r` and `i`, and `zs` as `z`. Labels are
case-sensitive, and Gaia filters are not supported.

`Y` is not the same filter as `y`. It is published in both AB and Vega, so it is only calibrated if the table gives the
system. `K` is not the same filter as `Ks`. `K'` and the K band of 2MASS are not read as `K`.

The offsets are the Johnson-Cousins and 2MASS approximations of Blanton & Roweis (2007), and the values in the WISE
All-Sky release documentation. The wavelengths and offsets of `Y` and `K` are those of the UKIRT WFCAM filters in Table 7 of
[Hewett et al. (2006)](https://ui.adsabs.harvard.edu/abs/2006MNRAS.367..454H). `Y` filters differ between telescopes, so for
another one it is better to define your own.

## Swift UVOT

| Filter | Wavelength (Å) | AB − Vega (mag) |
| --- | --- | --- |
| `UVW2` | 1928 | 1.73 |
| `UVM2` | 2246 | 1.69 |
| `UVW1` | 2600 | 1.51 |
| `U` | 3465 | 1.02 |
| `B` | 4392 | −0.13 |
| `V` | 5468 | −0.01 |

The optical filters are called `UVOT.U`, `UVOT.B` and `UVOT.V` in the final table, since they differ from the ground-based
ones.

## HST and JWST

The pivot wavelengths and Vega zero points come from the
[SVO Filter Profile Service](https://svo2.cab.inta-csic.es/theory/fps/), and are specific to each camera. ST magnitudes
are converted with the pivot wavelength.

| Camera | Filters |
| --- | --- |
| `HST/WFC3_UVIS` | F218W, FQ232N, F225W, FQ243N, F275W, F280N, F300X, F336W, F343N, F373N, FQ378N, FQ387N, F390M, F390W, F395N, F410M, FQ422M, F438W, FQ436N, FQ437N, F467M, F469N, F475W, F487N, FQ492N, F475X, F200LP, F502N, FQ508N, F555W, F547M, FQ575N, F350LP, F606W, FQ619N, F621M, F625W, F631N, FQ634N, F645N, F656N, F657N, F658N, F665N, FQ672N, FQ674N, F673N, F689M, F680N, FQ727N, F600LP, FQ750N, F763M, F775W, F814W, F845M, FQ889N, FQ906N, F850LP, FQ924N, FQ937N, F953N |
| `HST/ACS_WFC` | F435W, F475W, F502N, F555W, F550M, F606W, F625W, F658N, F660N, F775W, F814W, F892N, F850LP |
| `HST/WFPC2` | F160BW, F122M, F157W, F170W, F185W, F218W, F255W, F300W, F336W, F343N, F375N, F390N, F380W, F410M, F439W, F437N, F450W, F467M, F469N, F487N, F502N, F555W, F547M, F569W, F130LP, F165LP, F588N, F606W, F622W, F631N, F656N, F658N, F675W, F673N, F702W, F791W, F814W, F785LP, F850LP, F1042M |
| `HST/WFC3_IR` | F098M, F105W, F110W, F125W, F126N, F127M, F128N, F130N, F132N, F139M, F140W, F153M, F160W, F164N, F167N |
| `HST/ACS_HRC` | F220W, F250W, F330W, F344N, F435W, F475W, F502N, F555W, F550M, F606W, F625W, F658N, F660N, F775W, F814W, F892N, F850LP |
| `HST/ACS_SBC` | F122M, F115LP, F125LP, F140LP, F150LP, F165LP |
| `JWST/NIRCam` | F070W, F090W, F115W, F140M, F150W, F162M, F164N, F150W2, F182M, F187N, F200W, F210M, F212N, F250M, F277W, F300M, F323N, F322W2, F335M, F356W, F360M, F405N, F410M, F430M, F444W, F460M, F466N, F470N, F480M |
| `JWST/NIRISS` | F090W, F115W, F140M, F150W, F158M, F200W, F277W, F356W, F380M, F430M, F444W, F480M |
| `JWST/MIRI` | F560W, F770W, F1000W, F1130W, F1280W, F1500W, F1800W, F2100W, F2550W |

If the paper does not give the camera, the first one in this table that has the filter is used, and the row is flagged
`cam?`.

NICMOS, STIS, NIRSpec and the older HST cameras are not supported. Neither are grisms, polarizers, ramp filters and
coronagraphs. The full list of values is in
[`space.py`](https://github.com/gmzsebastian/transientdata/blob/main/src/transientdata/space.py).
