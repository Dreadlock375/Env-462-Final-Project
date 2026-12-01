# Historical 5-minute workflow — v0.2.0 legacy reference

**v0.2.5:** the active historical command is now the frozen [production workflow](PRODUCTION.md). The following describes the previous seven-case calibration implementation, available explicitly through `bash workflow.sh historical5-legacy` (or the v0.2.0 tag). It is not required for production.


After preparing the corrected 5-minute routing, inventory and accepted glacier
production, run `bash workflow.sh historical5-legacy`. No meteorological or OGGM data
are downloaded by this command. Run on the project development branch.

The runner executes, in sequence:

1. Conservative spherical-area weighted remapping of all nine daily native ERA5
   variables to the fine catchment bounding box plus one cell of padding. The
   input remains ERA5 at 0.25-degree information content; no terrain or bias
   correction is implied. Writes `data/processed/5min/climate/`.
2. Glacier export from checksum-verified daily CSVs and reports (both coarse
   and fine production paths). The overlap/whole-RGI area ratio is capped at
   one, as in the reference model. Volumes are assigned to the largest in-mask
   overlap cell, not a verified terminus. Static cover uses represented polygon
   overlap, not whole-glacier model area. Ten reviewed source omissions remain
   explicit. Writes `data/processed/5min/glacier_forcing/`.
3. CWatM pilot from January 2005 through July 2006 with 2005 spinup. It uses the
   corrected LDD, verifies the runtime catchment cells and outlet upstream area,
   and compares actual imported glacier melt, rain, cover and pre-routing runoff
   combination against the prepared forcing. The pilot is a coupling check,
   not an independent full catchment storage-water balance closure test.
4. Seven predefined calibration cases, using 2006–2012 only (2005 spinup).
   Selection minimizes mean absolute relative annual peak magnitude error, with
   NSE as tie-break. This is a compact search, not global optimization. The
   original 30-minute parameters are a starting candidate, not imposed.
5. Full 2005–2019 baseline and selected parameter simulation. Report calibration
   and untouched 2013–2019 holdout metrics, with the original observation
   fingerprint verified and calibration-prefix consistency checked.
6. Figures (PNG/PDF), including hydrographs, annual maxima, climatology,
   flow duration, peak errors, basin, glacier cover, glacier inputs and the
   candidate calibration comparison. The evidence bundle is automatically
   generated at `archives/5min_historical_review.zip`.

## Configuration decisions

The fine dataset provides a single soil hydraulic map set, so forest and
nonforest use those same fine-grid files rather than silently mixing 30-minute
inputs into the fine run. The latest available historical landcover year
within 2005–2018 is used as the fixed landcover year. The generated settings
and report retain the actual year. Water demand, irrigation, reservoirs and
lakes remain disabled as in the historical reference. CWatM recomputes upstream
area internally from corrected LDD and fine cell areas; the original `ups.nc`
remains untouched and is not substituted as a model input. All raw data and
30-minute configuration/output paths are preserved.

## Restart and inspect

Repeat the same command after an interruption. Completed stages are reused
only when their input and output hashes match. A partial climate/export stage
is rebuilt; completed CWatM cases are reused and failed/interrupted case
folders are archived by the existing hydrology runner. If provenance differs,
the runner stops rather than replacing results. Do not remove a stage without
first inspecting the reported mismatch. Logs are in the individual
`results/5min/hydrology/<case>/run.log` files. For figures only use
`bash workflow.sh visuals --resolution 5min` (all six groups, or select one).
To regenerate the compact original release figures and review ZIP, use the legacy historical command. The default `historical` and `visuals` commands now use v0.2.5.
Use `historical --resolution 30min` and `visuals --resolution 30min all`
for coarse outputs. `rebuild-reference` retains its strict coarse meaning.
See `RESOLUTIONS.md` for acquisition, release checks and limitations.
