# Historical visualization tools

Run from the project root with the existing OGGM environment:

    bash workflow.sh visuals
    bash workflow.sh visuals hydrology --format png
    bash workflow.sh visuals observations
    bash workflow.sh visuals calibration
    bash workflow.sh visuals basin
    bash workflow.sh visuals glaciers
    bash workflow.sh visuals climate
    bash workflow.sh visuals --resolution 30min all
    bash workflow.sh visuals --resolution 30min basin

The default is 5 minutes. Either resolution accepts every group and every
output format. Observation figures describe the same WAPDA station at both
resolutions; all other groups use their selected resolution's outputs.

The default output formats are PNG (300 dpi) and PDF. Figures are written to
`results/5min/figures/<group>/` for 5 minutes or
`results/figures/<group>/` for 30 minutes. The `--format` option accepts `png`, `pdf`, or `both`.
The command reads existing scientific outputs only: no downloads, recalibration,
or glacier calculations. Each group writes a `figure_manifest.json` with input
SHA-256 fingerprints, generated file paths and any omitted plots. Missing optional
inputs are reported; a missing required input or malformed data fails the group.
Re-running replaces figures with the same names; the manifest is the list of
figures produced on that invocation (older files may remain). All figures are
ignored by Git and must be reviewed for observation-data redistribution rights.

The compact 11-figure release suite at `results/5min/figures/` (flat files,
not group subdirectories) remains unchanged. The historical workflow still
produces that suite and its review ZIP. To regenerate only that legacy suite
and review archive, run `bash workflow.sh visuals --resolution 5min release`.
The expanded grouped toolkit does not overwrite the compact manifest or review
archive, and does not change any numerical reference fingerprints.

## Inputs and interpretation

- **Observations:** original Besham Qila per-station WAPDA CSV (2005–2024 in the
  current dataset); if absent, prepared daily observations with an explicit note.
  Missing days are gaps, not interpolated. Full calendar-year completeness counts
  only days containing finite observations.
- **Hydrology:** `results/hydrology/calibrated/validation_daily.csv` and its
  validation report (5-minute equivalents: `results/5min/hydrology/evaluation/`). Shows uncalibrated and calibrated hydrographs, calibration
  and validation intervals, climatology, annual daily maxima, scatter, duration,
  seasonal bias, cumulative volume, peak magnitude/timing error and summary.
- **Calibration:** final evaluation report plus the current calibration search
  report, or `results/hydrology_pre_relocation/calibration/report.json` if the
  current search report is absent (30 minutes only). The 5-minute group uses
  `results/5min/hydrology/calibration/report.json` and its seven cases. The fallback preserves the original completed
  calibration search after relocation; its path is recorded. No candidate
  results are inferred from a final run alone.
- **Basin:** resolution-specific catchment cells (0.5° or 1/12°), routing arrows, model outlet, WAPDA gauge,
  glacier polygon overlap and provisional release-cell counts. The fine group
  reads the corrected LDD and verified fine inventory, and separately maps
  represented glacier coverage (excluding omissions). When the local
  RGI shapefiles are available, an additional map displays real glacier outlines
  (whole candidate polygons, including portions beyond the catchment). No online
  basemaps are used. The catchment and release locations remain provisional.
- **Glaciers:** export manifest and regional NetCDF melt/rain input maps. Daily,
  monthly and annual forcing and spatial release volumes are not routed river
  discharge. Melt and rainfall are separate inputs to CWatM. A true outlet
  runoff-component breakdown requires additional model output/tracer work; do
  not subtract glacier input from river discharge to infer non-glacier runoff.
- **Climate:** monthly and annual area-weighted ERA5 conversion report, prior
  to the empirical CWatM precipitation correction. Fine figures use the fine
  climate report and derive annual temperature means weighted by days per month.
  The finer hydrological grid does not imply finer native ERA5 information.

All figures describe the present ERA5 historical baseline; obsolete W5E5 runs
are not required. Annual maxima refer to daily-average discharge, not
instantaneous flood peaks. No changes to hydrological or glacier physics are
needed for the toolkit.

## Local transfer archives

Keep temporary uploads, downloaded source patches, and transfer manifests in
`archives/`, which is excluded from Git. For example:

    mkdir -p archives
    git status > archives/git_status.txt
    git diff > archives/local_changes.patch

Do not commit raw observations, credentials, model caches, or generated figures.
Work on `development` and publish only reviewed, tested milestones to `main`.
