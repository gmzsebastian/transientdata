# Troubleshooting

Start with the log. It says which files were found, which tables were skipped and why. After a failed run, the output
tables of the last successful one are still in place.

## Downloads

**`Cannot resolve ... Check the bibcode or set ADS_TOKEN`**
: The paper was not found. Copy the bibcode again from ADS, including the dots. If it is right, set an
  [ADS token](installation.md#ads-token-recommended). SIMBAD does not have every paper.

**`Check manually`**
: A file could not be downloaded, often because the publisher blocks automatic access. Open the address in
  your browser and [add the table by hand](guide/papers.md#add-a-table-by-hand).

**`Unconfirmed supplement URL`**
: The package guessed this address and nothing was there. It only matters if a table you expected is missing.

**`No usable download`**
: No data were found at all. See `manifest.json` in the paper's folder, then add the table by hand.

## Tables

**`No supported photometry table`**
: Nothing looked like photometry. Open `tables/index.csv` in the paper's folder to see what was found. The data may
  only be in a PDF or a figure. If the table is there but its layout is unusual, use a
  [project file](guide/projects.md).

**`Skipped ... no recognized MJD, JD, HJD, BJD or date header`**
: Normal for tables that are not photometry. If this one is, it may give phases or shifted dates, which need a
  project file.

**`Skipped ... flux density requires an explicit Jy, mJy or uJy unit`**
: Often a table of spectra. If it is photometry, state the unit with `flux_unit` in a project file.

**`Left out of ... columns not read as photometry`**
: Columns that look like magnitudes but were not used, such as absolute magnitudes. Check that none of them is one
  you need.

**`Several objects in ... Specify target=`** or **`No measurements for ... Found ...`**
: Use the name of the object as written in the table. The message lists the names.

## Results

**Points are missing.** See why with [this script](examples.md#find-out-why-rows-were-rejected). The usual reasons
are a time before a phase zero that you set, or no published error.

**Rows have a magnitude but no flux.** The filter was not recognized, or there was none. With the flag `noSys`, the
filter is `Y` and the paper does not say if it is AB or Vega. The published magnitude is
kept, but it is not on the AB scale. You can define the filter in a [project file](guide/projects.md).

**One paper is offset from the others.** Look at its flags. `sys?` means that the magnitude system was assumed, which
matters by more than 1 mag in the Swift UV filters. `ext?` means that the paper may have corrected for extinction.
If the paper gives the answer, state the extinction treatment with
[`mw_ext` and `host_ext`](guide/calibration.md#extinction), and the magnitude system in the
[project file](guide/projects.md#correct-an-automatic-mapping).

**A paper is rejected with `law`.** Its values are already corrected for extinction, and the correction cannot be undone.
The log says what to do. See [extinction](guide/calibration.md#extinction).

**Points appear twice.** Two papers may have published the same observation. The package keeps both.

**Phase zero is too early or too late.** The default is the first detection, or the earliest limit if there are no
detections. The log says which. A limit that is not marked as one in the table is read as a detection. Set
[`reference_mjd`](guide/calibration.md#phase-zero).

## Files

**`Existing results without .../transientdata.json`**
: The folder has results but not the settings that made them. Restore the file, or use another `output_dir`.

**`... is from an earlier version`**
: Earlier versions saved the earliest measurement of each paper in `transientdata.json`, which could be an upper limit. Run
  `process_paper` for any paper of the target. The other papers are updated from their local files, and the log says so.

**`Wrong target or changed configuration`**
: The project file changed after some of the results were made. Run the whole pipeline again with `run_pipeline`.

**`... differs from the current download manifest`**
: A downloaded file was edited. Run `process_paper` again for that paper with an
  internet connection, and the original is downloaded again.
