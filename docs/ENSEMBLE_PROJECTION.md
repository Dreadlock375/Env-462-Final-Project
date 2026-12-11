# Consolidated long-horizon production (technical reference)

## Individual member command

For a fresh rebuild use [WORKFLOW.md](WORKFLOW.md); this stage assumes all initialization and acquisition gates have passed.

```sh
bash workflow.sh ensemble-project --model GFDL-ESM4 --scenario ssp370 --jobs auto
```

The default endpoint is 2100. `--through 2040` (or another forcing-block end)
can request a shorter checkpoint; rerun the default command to extend it. Do
not request a shorter endpoint after a longer combined projection exists.
All forcing and production are local/offline. If the selected member's forcing
report does not exist, the controller prepares its forcing automatically from
the complete acquisition inventory. A changed or incomplete authenticated
forcing report blocks rather than silently replacing existing files.

The original GFDL-ESM4 SSP3-7.0 2020–2030 coupled output is authenticated and
referenced in place. Its native/fine forcing regression must be exact. Its
January 2031 glacier geometry, finite fallback stocks and 31 December 2030
native CWatM and adapter snapshots initialize the first new block. Other GCMs
or scenarios independently start from the original January 2020 glacier and
December 2019 hydrological states. They do not inherit GFDL's 2031 state.

For each block, automatically:

1. Authenticate preceding glacier inventory, geometry/stock and CWatM states.
2. Parallel OGGM block continuation (one worker per archive group). Reuse
   original climate pixel/elevation, calibration, dynamics, daily allocation,
   and annual mass-conservation checks. Save daily/monthly flux, annual geometry
   and complete geometry for each surviving dynamic glacier.
3. Aggregate on-glacier melt/rain at existing release cells and glacier area
   with fixed polygon-overlap weights. Check continuity at the first annual
   state, area/flux conservation, cell capacity and bounded fallback extent.
4. Run CWatM with the authenticated fine forcing and original frozen parameters.
   Restore the prior native state and adapter fields with the tested correction;
   apply annual glacier-cover transitions exactly once, including the first day.
   Save native and distributed boundary states at block end. Verify daily flux,
   precipitation and area, discharge, transition residuals, state continuity and
   catchment water conservation before authorizing the next block.
5. Combine the exact pilot prefix (where applicable) and new blocks into one
   cumulative trajectory. Write a review archive after each completed block.

The glacier and hydrology states are passed across block boundaries; blocks
are not independent climate experiments. The OGGM off-glacier hydro snow
bucket is not carried between blocks, because off-glacier fluxes are excluded
and CWatM handles the deglaciated land. The new block-restart procedure has not
yet been demonstrated to equal a single uninterrupted 81-year OGGM run.

## Explicit approximations and stop gates

* No regrowth after a zero-area, zero-volume annual state; the valid dynamic
  trajectory is retained through the zero-stock boundary. Raw OGGM mass budgets
  must close before an irreversible extinction policy is applied.
* Existing fixed fallback glaciers retain the preceding finite snow/ice stock
  and original fixed bins, or the prior authenticated domain-fallback geometry.
  New OGGM domain-boundary failures only may switch to fixed geometry from the
  start of that block; all other errors block. No boundary check is disabled.
  Cumulative origin-area of domain fallbacks, including previously switched
  glaciers, is limited to 0.5% of the initial represented basin glacier area.
  This is a conservative provisional scope limit, not a validated error bound.
* Fixed geometry potential melt is capped by available water-equivalent stock
  plus snowfall. The fixed area remains until an annual zero-stock boundary;
  subsequent years have zero glacier flux and area. No water is discarded at
  extinction. Fixed stocks are proxies, not simulated evolving ice thickness.
  Report unmet potential melt and separate proxy volumes. A switch from dynamic
  ice to a proxy is a classification change, not a physical volume loss; the
  boundary reclassification table and combined stock retain this distinction.
* No extra glacier omissions or silent clipping of excess area. A fully
  glacierized cell changing its land fraction remains unsupported and blocks.
* The same 0.01 m3 per-cell transition residual and catchment balance gates
  (<0.01% signed, <0.05% summed absolute daily) are retained.
* Bias-adjustment uncertainty, persistent summer snow, static glacier release
  locations and coarse climate inputs remain scientific limitations. Monitor
  annual minimum August snow storage instead of downloading independent MODIS
  data. This is a provisional projection, not a validated flood forecast.

## Checkpoints and storage

Member directory:
`results/5min/future/ensemble/<model>/<ssp>/projection/`
Each new block has `individual/`, `groups/`, `maps/`, `cwatm/`, coverage,
geometry and hydrology reports. Completed individual exports are staged
atomically. A failed CWatM attempt is preserved separately. Complete blocks
and forcing are authenticated and reused on restart. Source fingerprints bind
checkpoints; do not edit scientific controller files mid-run. All data remain
inside ignored project directories; temporary extracted glacier directories
are removed after successful export. Retained block geometry, forcing and
restart files can require substantial space. The 8 GiB reserve is a planning
safeguard, not a guaranteed disk quota. No prior validated data are deleted.
Use one member at a time; a future archival/pruning policy is needed if the
whole ensemble will exceed available storage.

Cumulative `daily_discharge.csv`, `annual_hydrology.csv`, `annual_geometry.csv`,
`boundary_volume_reclassification.csv` (when multiple blocks), and `report.json`
are written under the member's `projection/` directory. Review archives under
`archives/` include per-block daily budgets, transition records, glacier
summaries, geometry and run receipts; raw NetCDF states are not included.
The `*_review.zip` is refreshed after each successful block. If stopped by a
verification gate, upload `*_blocked.zip` (includes the active block coverage,
worker errors and CWatM log when present). A completed member reports
`ENSEMBLE_MEMBER_PROJECTION_COMPLETE_PROVISIONAL` (29,585 days).

This update adds a separate controller and does not modify v0.3.0 scientific
sources or the already verified forcing implementation. Unit and archived-data
regressions are not substitutes for actual OGGM/CWatM runtime tests.

## Full ensemble orchestration

For the final 15-member production run use `bash workflow.sh ensemble-run
--jobs auto`. It automatically prepares missing forcing and resumes the member
controller while authenticating completed members and incorporating them in a
global results index. See [complete ensemble production](ENSEMBLE_PRODUCTION.md)
for filters, storage, resumption, audit scope and release reproducibility.
