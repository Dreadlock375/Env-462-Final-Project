# Historical process diagnostics (development only)

The purpose is to investigate the fine-grid discharge deficit without changing
calibration or the v0.2.0 historical references. The pinned CWatM model is
instrumented in memory for this separate command; its source checkout and the
historical settings template are not modified. No glacier production or climate
acquisition is performed. Both completed historical runs and their original
calibration outputs must remain available locally.

```bash
bash workflow.sh diagnose --pilot  # D3, 2005 through 7 January 2006
bash workflow.sh diagnose          # D1, D2, D3, 2005–2019
```

Run the pilot first on the actual installation. It checks initialization,
all seasons of the 2005 spin-up, the first seven evaluated days, runtime fields,
and discharge reproduction against the frozen fine simulation. The pilot and
full run have independent output directories. The complete command runs the
three cases sequentially, verifies available local inputs and uses existing
prepared glacier and meteorological forcing. It requires no internet access.

| Case | Resolution | Precipitation conversion | Other calibration parameters |
|---|---|---|---|
| D1 | 30min | 60.48 (0.70) | Frozen coarse |
| D2 | 5min | 60.48 (0.70) | Same as D1 |
| D3 | 5min | 51.84 (0.60) | Same as D2 |

D1–D2 is not a controlled resolution-only experiment: the catchment boundary,
spatial maps, land cover and glacier membership differ. D2–D3 isolates the
precipitation scaling. No selection of new parameters is made. D1/D3 are
checked against the full cached historical discharge series, D2 against the
available 2006–2012 coarse-start calibration series. The pilot checks only its
available prefix. 2005 is retained for water accounting but is not evaluated
against observed discharge. The previously examined 2013–2019 period is not a
new untouched holdout.

## Accounting

Depths in metres for non-glacier hydrological processes are multiplied by
`cellArea * (1-fracGlacierCover)`. The fixed historical glacier fraction is
required at every timestep. Glacier melt and liquid precipitation are already
volumes; do not multiply them by cell area. `EvapoChannel` is converted from
metres on the full cell after routing; channel storage is already in m3.
Outlet volume is computed from CWatM's substep-mean discharge, not its
end-of-day flow; both are retained and compared to the daily discharge report.

The pre/post storage snapshots include land (snow + soil + interception),
groundwater, runoff-concentration and channel storage. Snow, soil and
interception are also reported individually but never added to land storage
again. Initial storage is recorded before the first dynamic step. Residuals
are signed inputs minus outputs minus changes in storage. Separate ledgers
are provided for snow partition, snow storage, land+groundwater, concentration,
glacier coupling, routing and total catchment. The catchment ledger excludes
OGGM's internal ice and snow storage: external glacier runoff is its boundary
input. `IceMelt` is a seasonal snow-module melt component, not glacier melt.
Land ET includes snow evaporation; the latter is reported separately for
interpretation, not added again. Interflow, direct runoff and baseflow are
pre-concentration contributions, not source attribution at the outlet.

The scope is deliberately the historical configuration with no water demand,
irrigation, water bodies, external inflow or MODFLOW. A residual is not
silently forced to zero, and successful execution is **not** a proof of closure.
Closure tolerances and any persistent errors will be assessed after inspecting
the first actual runs. Signed residuals and the sum of absolute daily catchment
residuals are both reported to prevent cancellation from masking errors.

Upstream variable semantics were reviewed against the pinned CWatM commit
`5baaadd8c4379f4e82956b31c1d4b90d3ebf7e00`, specifically `cwatm_dynamic.py`,
`landcoverType.py`, `readmeteo.py`, `snow_frost.py`, `runoff_concentration.py`
and `routing_reservoirs/routing_kinematic.py`.

## Generated files and cleanup

- `results/diagnostics/pilot/` and `results/diagnostics/historical/`: per-case
  settings, local logs, daily basin CSVs, provenance and checksums. The full
  run also generates monthly and annual tables, a calendar-month climatology,
  eight plots in PNG/PDF, and a summary. Fluxes and stores are in m3 unless
  otherwise named; climatology depth is normalized by each case's total area.
- `archives/historical_diagnostics_pilot.zip`: pilot summary and case report.
- `archives/historical_diagnostics_review.zip`: full compact review package
  containing aggregate outputs, plots and reports (no raw WAPDA daily series,
  large gridded data, credentials, or local logs).
- `runtime/`: existing temporary/cache location. No new top-level directories.

Completed cases are reused only if input provenance, settings and output hashes
match. On interruption a case is restarted from its initial state, retaining
at most one failed attempt, rather than resuming an incomplete model state.
The shared diagnostic lock prevents two diagnostic commands running together.
Do not run the diagnostic workflow concurrently with historical model rebuilds
or any operation changing its inputs. If intentional source changes invalidate
a checkpoint, move the diagnostic directory to `archives/` (or delete it after
review) before starting the new experiment; never delete a historical baseline.
The existing `.gitignore` excludes all generated directories above.

## Fine-grid input audit (no simulation)

```bash
bash workflow.sh diagnose --inputs-only
```

This is independent of the coarse spatial products and existing diagnostic
runs. It authenticates the frozen 5-minute climate and glacier products and
native ERA5 input, reads the fine-grid maps and pinned snow source, and checks
all nine daily meteorological fields against an independently calculated
spherical-overlap operator. A source-side integral over the exact union of
active fine-grid cells checks precipitation conservation without comparing
inconsistent catchment boundaries. CWatM-supplied cell areas are evaluated
separately from ideal spherical areas. Small float32 rounding differences
are expected; the report retains errors and counts outside the declared
roundoff tolerance. No inputs or model settings are overwritten.

The audit records the fine-grid DEM, elevation standard deviation, relative
elevation fields, soil and groundwater map statistics, and current snow and
meteorological configuration. It reports climatology by 1000 m DEM elevation
bands for 2006–2019. Cold-day precipitation and positive degree days are
proxies calculated from the supplied mean air temperature, not simulated
snowfall or snowmelt; the CWatM snow module's subgrid elevation bands are not
reconstructed or evaluated by these proxies. Map-level masked values and
ambiguous coordinate schemas are reported, not infilled. The pinned snow
source excerpt allows review of the actual temperature adjustments.

The existing ERA5 acquisition does not include surface geopotential. The
first audit needs no additional download and explicitly reports this gap.
If a separately obtained, authenticated ERA5 surface geopotential NetCDF
on the native grid is available, place it at
`data/climate/era5/static/era5_geopotential_025deg.nc` (one static `z` or
`geopotential` field, m2 s-2). The audit records its checksum and computes
fine-minus-remapped-ERA5 elevations and illustrative lapse-rate differences;
this is not an applied temperature correction or proof of data provenance.

Outputs are confined to `results/diagnostics/input_audit/` and
`archives/5min_input_audit.zip`. Both are already Git-ignored. The archive
contains only compact CSV/JSON and relevant snow-source excerpts; it excludes
raw daily WAPDA data, gridded time series, credentials and logs. The audit
uses the existing diagnostic lock and replaces its own outputs on repeat.
Do not run it concurrently with commands changing historical inputs. No
coarse diagnostic cache or existing model output needs to be deleted.

### Fine-grid terrain forcing experiment

After acquiring authenticated ERA5 surface geopotential, run
`bash workflow.sh diagnose --terrain --pilot`. This prepares a separate five-field
forcing variant under `data/processed/5min/climate_terrain/` and runs T1 through
7 January 2006. Review `archives/5min_terrain_pilot.zip` before running
`bash workflow.sh diagnose --terrain` (which reuses the pilot and the completed
D2/D3 controls). `--prepare-only` prepares forcing without CWatM execution.
The full experiment writes `results/diagnostics/terrain/historical/` and
`archives/5min_terrain_review.zip`. No 30-minute run or glacier recalculation.

A fixed 6.5 K/km lapse rate corrects mean/min/max temperature at active fine-grid
cells using remapped ERA5 geopotential height and the fine DEM. Pressure uses a
dry-air hypsometric approximation; specific humidity preserves liquid-water
relative humidity implied by daily mean inputs (apparent supersaturation is
reported, not clipped). This is a sensitivity experiment, not validated
meteorological downscaling. Precipitation, wind, radiation, glacier forcing,
within-cell snow bands and initialization remain unchanged. The inactive halo
is unchanged. Existing historical results and diagnostic controls are read-only.
The daily mean and end-of-day discharge are evaluated separately; no automatic
parameter selection is made. All products are already covered by `.gitignore`.
