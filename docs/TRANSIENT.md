# Transient glacier coupling — development pilot

The v0.2.5 historical release remains frozen. Run `bash workflow.sh transient --audit-only` to capture the pinned CWatM implementation's glacier/land-cover reader and runoff accounting lines. Run `bash workflow.sh transient --fetch-prepro` to acquire the isolated Hassanabad Glacier I (RGI60-14.05446) L4 directory and compute 2005–2019 OGGM transient geometry and monthly hydrology (2020 is the terminal state). This can download the containing preprocessed archive group. `bash workflow.sh transient` uses the cached directory/archive offline. Missing spinup geometry or changed climate is a blocking condition, not grounds to substitute a different source. No production settings or results are modified. The pilot will recalculate on rerun; it does not reuse an unauthenticated transient output.

The pilot uses the archived dynamic spinup geometry at 2005 and L4 calibrated monthly mass balance, with archived Glen A and sliding parameter. L4 calibration may differ from the fixed L3 calibration, so comparison is not a controlled geometry-only experiment. OGGM 1.6.3 `run_with_hydro` corrects annual on-glacier melt and snowfall to close against ice-volume change. Its monthly fields contain masses in kg (even when metadata says kg/year); convert to water-equivalent m3 by dividing by 1000. Use start-of-year geometry and native ERA5 daily anomalies to distribute monthly totals by temperature-index melt weights and rain/snow partition weights. Explicitly record any zero-weight precipitation or uniform fallback. Daily mass is not an independently simulated daily mass balance. No off-glacier OGGM runoff is transferred, to avoid duplicate CWatM land runoff.

The sparse `area_allocation.csv` allocates absolute modeled area by original RGI overlap shares, not a glacier outline or terminus trajectory. `daily.csv` contains provisional release volumes at the existing largest-overlap cell. These are transfer diagnostics, not CWatM-ready forcing. Verify spatial capacity and routing before exporting any grid maps. The terminal 2020 state is not a 2020 flux record.

The pinned CWatM reader can update glacier fraction each year through `dynamic_fracIrrigation`; the current fixed land-cover mode does not update it. Simply enabling dynamic land cover would change other land classes as well. A subsequent integration pilot must isolate yearly glacier updates from non-glacier land-cover change, explicitly conserve snow/soil/interception storage during area change, handle ice advance and complete disappearance, and test runoff routing and water budget before basin deployment. Keep ERA5-based v0.2.5 unchanged. No CMIP6 downloads or basin-wide simulations yet.

Review `archives/5min_transient_glacier_pilot.zip`; contains source audit, annual geometry, monthly volumes and correction, daily reconstructed flux versus fixed reference, and provisional sparse area allocation. All generated data are ignored by Git.

## Changing-area runtime pilot

After the L4 Hassanabad export and a matching v0.2.5 production run, execute
`bash workflow.sh transient-coupling --jobs auto`. The fixed-coverage regression
(2001–2019) and synthetic retreat/advance stress test (2001–2006) run independently;
only after both pass does the actual Hassanabad substitution run (2001–2019).
`--pilot-only` stops after the two gates. No downloads or CWatM source modifications.
All cases have independent logs, checksummed plans and outputs in
`results/5min/glaciers/transient/coupling/`. A completed report is reusable only
if its provenance, plan and file checksums match. A failed attempt is retained
once. The private review ZIP is `archives/5min_dynamic_coupling_review.zip`.

The runtime adapter is deliberately experimental. It retains the original
normalized non-glacier land-cover proportions, with no global dynamic land-use
switch. On each January 1 from 2005, changed cells rescale snow layers, canopy
water, groundwater and the runoff-concentration queue by old/new land area.
Soil water is conserved on exposure; saturation excess is transferred to local
groundwater. The pinned soil routine limits extractable water using residual
moisture but does not impose that threshold as an actual stock floor. The
dry-exposure pilot allows below-residual storage without forced groundwater
withdrawal; the deficit is recorded in m3 at each transition. This is an
explicit alternative numerical hypothesis, not a validated soil model. Active
soil and groundwater stocks are checked after each step; zero-land transitions
still fail closed. Transition records are flushed immediately. The prior
fixed-case cache is accepted only for the exact old implementation hash and
reverified against all frozen daily diagnostic rows; provenance is preserved. The channel volume is not rescaled. The adapter verifies the
cell-level volume before and after the remap and the full daily basin ledger.
Component process residuals are post-remap; daily storage changes include the
transition, and `transitions.csv` separately records each component change.

Stress case: a bounded 25% of the original Hassanabad overlap is subtracted in
2005 and added above the original cover in 2006. Glacier liquid fluxes remain
fixed in this artificial test. The actual case replaces the fixed Hassanabad
contribution at the same provisional release cell with its transient daily
on-glacier liquid flux; the other glaciers are untouched. For 2001–2004 the
original synthetic spin-up forcing and coverage are retained. The plan verifies
encoded release-cell inputs, daily basin melt/rain, effective precipitation
and non-glacier area. Geometry is allocated using the existing overlap weights,
not mapped spatial retreat. The resulting soil/groundwater redistribution is
a mass-conserving numerical hypothesis, not a validated physical treatment of
advancing ice or newly exposed terrain. The near-constant Hassanabad geometry
is insufficient to approve whole-basin or future applications. In particular,
large retreat, completely glacierized cells, realistic changing soil/vegetation
and off-glacier snow processes require separate physical decisions and tests.

The frozen aggregate glacier flux is encoded as float32. Preflight checks that
each encoded release-cell volume is at least the rounded fixed Hassanabad
contribution. When subtraction yields a negative background solely because
the encoded aggregate equals the rounded-down individual value, use zero
background and record the encoding correction by date and flux in the case
report. Material mismatches fail before any simulation. The absolute replacement
volume is prescribed at runtime and its actual delta from the encoded baseline
is used for basin accounting. Previously completed no-replacement fixed and
stress cases may be reused only for the explicitly whitelisted implementation
hashes, identical plans/settings/input provenance, authenticated files and the
same scientific gates as new runs.

### Basin-wide historical transient production (development)

After the completed Hassanabad coupling gate, run
`bash workflow.sh transient-basin --fetch-prepro --jobs auto`. This runs the
OGGM stage in its pinned environment, then the full 5-minute historical CWatM
stage in its own environment. No changes to v0.2.5 or to the upstream CWatM
source are made. Do not run a historical simulation concurrently.

The inventory is exactly the represented glacier set of v0.2.5; previously
approved omissions remain excluded. The authenticated Hassanabad pilot is
reused. All remaining glaciers use the same L4 spin-up archive and 2005–2019
method as the pilot. The historical L3 archives do not replace L4 geometry.
Missing L4 archive groups are acquired only with `--fetch-prepro`. Downloads
are serialized and cached; group calculations use the resource-aware worker
pool (1.5 GiB planning allowance per worker). Successful per-glacier compressed
series and source hashes are retained; isolated extracted glacier directories
are discarded after export. Source archives are not deleted. The workflow
stops if free disk space falls below 8 GiB before the next download or glacier.
This is a guard, not a guarantee about the space needed by an individual archive.
Rerun the same command to resume. A group failure stops new submissions; an
individual failure is recorded and retried on the next invocation. Ten
consecutive failures stop the group. Do not delete the fixed production data.

`results/5min/glaciers/transient/basin/coverage.json` lists every pending or
blocked glacier. All previously represented glaciers must be included before
export; only the four explicit historical fixed fallbacks documented below
are allowed, with no new omissions. The
area gate also rejects over-capacity cells and any transition to/from completely
glacierized cells. In these cases review `archives/5min_transient_basin_coverage.zip`
or `archives/5min_transient_basin_area_gate.zip`. Do not clip or redistribute
ice arbitrarily to force the gate to pass.

The aggregate maps replace the full historical represented glacier fluxes rather
than subtracting rounded individual volumes. Area and liquid-water totals are
checked, flux maps are float32 with readback checks, and the pre-2005 synthetic
initialization uses unchanged fixed forcing. Annual area is distributed using
static polygon overlap weights and old release cells: this is not an actual
terminus or changing glacier footprint map. The tested CWatM adapter uses
annual area updates, checks each runtime glacier flux cell and records the
conservative storage transitions. No parameter search or calibration occurs.
Full-basin runtime validation remains mandatory; the single-glacier pilot does
not prove basin-wide numerical or physical correctness. The resulting archive
`archives/5min_transient_basin_review.zip` includes paired private observations,
metrics, glacier totals, annual geometry, daily budgets and transition records.
Keep it out of Git. This is a provisional historical experiment, not approval
for future climate projections.

### Explicit historical fixed fallback (four boundary failures)

The recovery run succeeded for four of eight incomplete L4 members. The four
remaining members (RGI60-14.02154, RGI60-14.02671, RGI60-14.09521 and
RGI60-14.09797) exceeded their OGGM flowline domains. For these IDs only,
when no valid transient checkpoint exists, retain the authenticated v0.2.5
fixed daily melt/rain series, original release cell, overlap multiplier and
original polygon area in each cell. No other new omissions or fallbacks are
accepted. Do not disable OGGM's boundary safeguard. The fallback is restricted
to this historical experiment; future simulations require separate treatment.
`coverage.json` distinguishes transient coverage from total represented coverage.
`glaciers.csv` identifies fixed members, with no fabricated geometry or mass
balance values. `annual_geometry.csv` includes the fixed overlap in basin area,
but its ice-volume column is explicitly transient-only. Original checkpoint
provenance is retained for both reviewed predecessor implementations, with all
other input hashes required to match. The cell-capacity and runtime conservation
gates are unchanged. Resume with `bash workflow.sh transient-basin --jobs auto`.

## Future preparation (read-only historical audit)

`bash workflow.sh future-prepare` authenticates the completed basin maps and
CWatM run, checks every transient geometry series, recomputes area and ice
volume totals, and ranks individual contributions to each annual area change.
It checks the retained Hassanabad 2020 model geometry against its original
hash and terminal area/volume. It produces a restart inventory and reconstructs one standard L4 glacier
contributing to the 2009–2010 area increase, requiring exact regression of
all four original numerical arrays before retaining its full geometry.
Use `--audit-only` to skip this one replay if needed. It does not reconstruct
all flowlines or claim that a hydrological restart is ready.

`bash workflow.sh future-prepare --fetch-climate` also requests regional ISIMIP3b
cutouts for GFDL-ESM4 r1i1p1f1 SSP3-7.0, using the documented Files API v2.
Use `--climate-only --fetch-climate` to retry acquisition without repeating the
historical audit. The four batches cover 2001–2010, 2011–2014, 2015–2020 and
2021–2030, nine fields each. The domain includes the existing ERA5 reference
pixels plus a halo. Requests follow the published naming convention; service
availability and returned file schemas must be checked locally. Raw cutouts
are not production forcing. Receipt hashes permit reuse. An interrupted zip
transfer may be repeated. No global files are requested.

The review archive is `archives/5min_future_preparation_review.zip`.
The previous export deliberately removed most full model geometry files.
Area/volume trajectories cannot restart OGGM. Reconstruct the terminal
flowlines from cached L4 archives with regression against the original
historical trajectories before projections. CWatM's restart must include all
stores and routing history; verify a split run against a continuous historical
run before adopting a restart. Neither gate is waived by this audit.

ISIMIP3b is bias-adjusted to W5E5, not our ERA5 calibration. Fit a trend-preserving
transfer on common-period distributions (2005–2019, joining historical and
SSP segments), not day-by-day weather. Verify precipitation amounts, wet-day
frequency, temperature range, humidity and energy forcing jointly, including
extremes. Then use consistent adjusted climate for both OGGM and CWatM and
apply terrain adjustments without duplicate lapse corrections. No climate
bias correction, projection simulation, or MODIS snow validation is performed
by this update. The four historical fixed fallbacks need a defensible future
policy; do not repeat fixed historical melt indefinitely.

## Future initialization (historical regression, no projection)

After `future-prepare --fetch-climate`, run:

```
bash workflow.sh future-initialize all --jobs auto
```

The independent stages are `climate`, `glaciers --jobs auto`, and `cwatm`.
No download is requested. `all` runs sequentially, attempts the other stages
if one fails, and returns nonzero if any fails. Do not run stages concurrently
unless enough memory and disk are available.

Climate: authenticate all 36 regional inputs and native ERA5. Remap the GCM
onto the original ERA5 0.25-degree grid with spherical overlap weights; use
2005–2019 calendar-month pixel means to derive additive temperature and
multiplicative nonnegative-field adjustments. Temperature ranges about tas
are separately scaled to preserve tasmin <= tas <= tasmax. The constant
monthly transformations preserve additive mean-temperature changes and
relative precipitation changes where defined; zero reference means receive
explicit treatment. This is a provisional mean-adjusted baseline, not QDM,
wet-day adjustment, extreme-event validation, or final 5-minute forcing.
The adjusted historical GCM sequence is not observed ERA5 weather.

Glaciers: reuse the two authenticated terminal pilot geometries, and replay
all other previously successful transient OGGM trajectories from local L4
archives. Require exact daily/monthly/annual regression and matching source
hashes before retaining complete geometry. Each output is checkpointed.
This retains complete annual trajectories for restart; storage requirements
are measured locally, with an 8 GiB reserve. The seven modelled extinct
glaciers are recorded. Four fixed historical fallbacks have no validated
future state; the original ten omissions remain documented. No new omissions
are silently accepted. No old output is overwritten.

CWatM: replay the authenticated basin simulation with native initial-condition
saving enabled on 2018-12-31 and 2019-12-31; then restart 2019 using saved
2018 conditions and the previous year's glacier cover. The same dynamic
adapter performs the 2019 area transition. Compare daily water ledgers and
terminal cell-state arrays with explicit numerical tolerances. A failed
native restart (including omitted state, date offsets or precision) blocks
projection; no forced storage reset is applied. This is a local regression
experiment, not yet verified on the full installed model. A future run would
still need to apply the 2020 area transition once to the verified 2019 state.

Review archives: `archives/5min_future_climate_review.zip`,
`archives/5min_future_terminal_review.zip`,
`archives/5min_future_restart_review.zip` (or `5min_future_restart_blocked.zip`).
Independent snow and glacier geometry validation, future fallback treatment,
and the actual 2020–2030 coupled projection are still pending.

### Future forcing and 2020 handoff candidate

After the exact corrected historical restart and terminal-state inventory, run
`bash workflow.sh future-forcing all` offline. This command neither downloads
climate nor reruns the historical hydrological simulation. Its independent
stages are `climate`, `fine`, `handoff`, and `glacier-pilot`. Generated files are
under `data/processed/5min/future/gfdl-esm4/ssp370/` and
`results/5min/future/forcing/`. Existing historical and initial monthly climate
candidate files are not modified.

The monthly mean precipitation adjustment is retained as a comparator. The new
candidate uses calendar-month rank resampling of ERA5 reference precipitation
(including dry days), then imposes a regularized projected monthly mean ratio.
For native pixel i, ratio = (target GCM mean_i + 0.1 * basin GCM mean ratio) /
(reference GCM mean_i + 0.1), with means in mm/day. The basin ratio uses the
actual area-weighted overlap of the 2325 active cells. The 0.1 mm/day prior is a
provisional sensitivity choice, not a calibrated physical parameter. No
positive precipitation is invented for an entirely dry ERA5 reference; such
pixels are flagged. Local temporal ranks are inherited from the GCM (ties use
regional daily intensity and stable date order). The candidate is NOT quantile
delta mapping: projected quantile changes and multivariate/spatial dependence
are not guaranteed to be preserved. A 2005–2012 fit and 2013–2019 holdout compare
wet-day frequency (>=1 mm/day), p95/p99, Rx1day, Rx5day and means. Per-pixel
precipitation/temperature diagnostics distinguish basin pixels from halo pixels.
Then a separate full 2005–2019 fit prepares a 2020–2030 candidate. The other eight
variables retain the original mean adjustments. No automatic scientific
acceptance or flood-projection permission is granted by these checks.

Fine-grid forcing uses the existing area-overlap and terrain routines and
writes nine CWatM-compatible daily NetCDF files for the 4018 days of 2020–2030.
The handoff authenticates the previous restart and terminal inventory and
allocates the terminal 2020 area to the same historical overlap weights;
capacity violations block further processing. It keeps the original static
cover, 2019 cover and 2020 target separate. The eventual CWatM controller must
restore the 2019 boundary before applying the 2020 target exactly once.

The isolated OGGM adapter pilot copies the retained Hassanabad directory (or
uses its local L4 archive), verifies the calibration and initial geometry, and
runs 2020–2030 with 2031 terminal geometry using a suffixed monthly climate file
at the original reference elevation and pixel. Monthly on-glacier water totals
are disaggregated with the existing daily kernel and checked against geometry
mass balance. The seven already extinct glaciers receive zero area and flux in
the future handoff policy, with no regrowth assumed provisionally. Four fixed
fallbacks receive separate climate-driven fixed-geometry melt/rain diagnostics
using authenticated original L3 parameters; these are not finite ice-volume
simulations and must not be used for long-term production without a finite
stock treatment. Original omissions remain documented. Missing cached archive
inputs fail rather than download. No future basin-wide OGGM export or CWatM
projection is launched in this update.

Review `archives/5min_future_forcing_review.zip` and
`archives/5min_future_glacier_pilot_review.zip` before proceeding. A blocked
forcing run includes its error in the first review archive; a missing local
OGGM archive or failed glacier calculation is identified in the second.

### Provisional 2020–2030 coupled projection

`bash workflow.sh future-project all --jobs auto` uses the verified January 2020
OGGM and December 2019 CWatM states, and the existing GFDL-ESM4 SSP3-7.0 candidate.
`future-project glaciers` runs only the export; `future-project cwatm` resumes
aggregation, humidity safeguarding and hydrology after complete coverage. No
archive acquisition is authorized. The original historical inputs are immutable.

The four fixed fallback glaciers are processed first: their L3 inventory-date
inversion ice volume is used as a provisional finite 2020 ice/snow stock proxy,
not a validated 2020 geometry. Snow minus melt updates the stock daily; any
exhaustion blocks the run instead of clipping fluxes or retaining ice-free
coverage. Their fixed polygon coverage and proxy volume are reported separately.
Terminally extinct glaciers have no runoff or regrowth. New disappearance is
allowed only if subsequent on-glacier flux and regrowth are zero. New domain
failures block coupling; no new omissions. All successful future exports and
full dynamic geometries are retained. Existing Hassanabad continuation is reused.

The daily mean inferred RH is capped at liquid-water saturation in active CWatM
cells only; all other forcing fields are unchanged. The cap is an explicit
approximation, not a validation of subdaily humidity. The original static
cover and landcover year are retained during native initialization; the exact
2019 boundary ledger is restored before the January 2020 transition. Annual
coverage is updated with the existing conservative state remapper; the January
2031 geometry is saved but not applied until a later simulation. Encoded glacier
fluxes, precipitation, storage transitions and integrated budget are checked.

Outputs are under `results/5min/future/projection/gfdl-esm4/ssp370`, with
provisional forcing in `data/processed/5min/future/gfdl-esm4/ssp370/` (the existing
future-forcing parent). Review archives are `5min_future_projection_review.zip`,
`5min_future_projection_coverage.zip` and `5min_future_projection_blocked.zip`.
The technical pilot does not establish climate-extreme validity, physical snow
storage validity, long-term glacier accuracy or future flood frequencies.
