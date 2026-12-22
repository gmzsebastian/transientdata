# Citing

**Cite the papers that published the data.** The `bibcode` column of `final_photometry.csv` lists
them, and the [examples](examples.md#count-measurements-by-paper) include a short script to count
the measurements from each one. A paper may itself compile data from other work, so check its text
for the original sources.

Please also mention `transientdata`, its version (`transientdata.__version__`) and the
[repository](https://github.com/gmzsebastian/transientdata), so that others can repeat the run.

Depending on what you used, consider citing:

- **HST or JWST filters.** The pivot wavelengths and Vega zero points come from the
  [SVO Filter Profile Service](https://svo2.cab.inta-csic.es/theory/fps/) (Rodrigo et al. 2012;
  Rodrigo & Solano 2020).
- **Milky Way extinction** (`mw_ebv` above zero). The corrections use the G23 extinction law
  (Gordon et al. 2023) through the
  [`dust_extinction`](https://dust-extinction.readthedocs.io/) package.
- The services used to find the papers, such as ADS, arXiv and SIMBAD.

`transientdata` is distributed under the
[MIT license](https://github.com/gmzsebastian/transientdata/blob/main/LICENSE.md). The license
covers the code, not the data it downloads.
