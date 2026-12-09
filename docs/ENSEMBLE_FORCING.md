# Long-horizon forcing preparation (v0.4.0 development)

Run `bash workflow.sh ensemble-forcing --model GFDL-ESM4 --scenario ssp370`.
The default is this first ensemble member. `--stage native` stops after native
forcing preparation; rerun without it to authenticate the cached native blocks
and build the fine-grid blocks. Other model/scenario choices use separate paths.
No network access, model simulation, or historical rerun is needed.

Input gate: the full 145-batch acquisition receipt is required. The selected
model/scenario's source batches are reauthenticated against the acquisition
report, exact filenames, coordinates, dates, units and checksums. The existing
ERA5 2005–2019, routing, geopotential and static 5-minute maps are authenticated.
The original climate data, historical states, v0.3.0 and frozen calibration are
not overwritten or regenerated.

## Method

* Native grid: same 0.25-degree ERA5 grid and overlap weights as v0.3.0.
* Temperature: calendar-month additive correction; temperature ranges use
  nonnegative multiplicative correction to preserve ordering. Other atmospheric
  variables except precipitation retain the original monthly ratio adjustment.
* Precipitation: the existing `future_forcing.rank_adjust` method is applied to
  2020–2030, 2031–2040, ..., 2091–2100 separately using the same 2005–2019
  reference for every block. This avoids using a single 81-year change factor.
  The 0.1 mm/day regularization prior and area weights are unchanged. It preserves
  regularized monthly block mean changes but not projected quantile trends or
  spatial storm structure. Discontinuities at block boundaries are possible.
  Dry-reference active cells with future wet climate are rejected rather than
  silently assigning unsupported precipitation.
* Fine grid: unchanged spherical overlap mapping, historical active-cell lapse,
  pressure and humidity corrections, then the existing saturation cap on encoded
  float32 active-cell humidity. All nine variables are checked after encoding.
* The 2020–2030 GFDL-ESM4 SSP3-7.0 block must reproduce every encoded native and
  fine-grid value of the authenticated v0.3.0 pilot, including humidity-capped
  forcing. A mismatch blocks processing and writes per-variable diagnostics.

## Outputs

Each block has `native/daily_native.nc`, a monthly adjustment table and annual
precipitation diagnostics; `fine/` has nine separately named NetCDF fields and
basin daily precipitation/temperature. Each directory is atomically staged and
checksummed. The block directories are under
`data/processed/5min/future/ensemble/<model>/<ssp>/<first>_<last>/`. Review
metadata is under `results/5min/future/ensemble/<model>/<ssp>/` and a ZIP under
`archives/`. The 8 GiB reserve is checked in addition to the next block's
estimated uncompressed payload. Do not delete completed block directories or
modify their receipts. Interrupted blocks rebuild; authenticated completed blocks
are reused. Do not process every member's fine-grid inputs simultaneously on a
space-constrained machine.

`ENSEMBLE_MEMBER_FORCING_COMPLETE_PROVISIONAL` means all 29,585 daily records
in eight blocks are available. It does NOT authorize a coupled 81-year run.
The long-horizon glacier and CWatM controllers must be implemented separately,
with continuous states across block boundaries and explicit handling of finite
stock depletion, annual cell capacity and persistent snow. Do not substitute
these forcing paths into the hard-coded v0.3.0 controller. The block boundaries
are for forcing preparation, not independent model initializations.
