# v0.2.5 — frozen 5-minute historical production

This release promotes the validated `L_C5_p725` configuration, not the
experimental search. With prepared inputs, run:

```bash
bash workflow.sh historical
```

`historical5` is an alias. `rebuild-source` acquires the required inputs and
then invokes this same production workflow. There are no prerequisite
`diagnose` runs and no parameter search. Previously accepted glacier production,
remapped meteorology, terrain correction and the authenticated full replay
forcing are reused. The old 30-minute static/native preprocessing dependency
remains for cold builds, but no coarse hydrological simulation is required.
The original coarse and v0.2.0 commands and diagnostic source are retained for
reproducibility; do not delete their files blindly. Existing numerical helper
source is intentionally unchanged to preserve its validated fingerprints.

## Frozen configuration

| Setting | Value |
|---|---|
| Active cells | 2,325 |
| Basin area | 164,417.54 km² |
| Native daily ERA5 | 0.25°, remapped conservatively to 5′ |
| Terrain temperature lapse | 0.0065 K/m |
| Precipitation multiplier | 0.725 (`precipitation_coversion=62.6400`) |
| `SnowMeltCoef` | 0.005 |
| `TempMelt` | −1°C |
| `TempSnow` | 1°C |
| `IceMeltCoef` | 0.0035 |
| `manningsN` | 2.0 |
| Initialization | 2001–2004 replay of 2005–2008, actual 2005 |
| Calibration | 2006–2012 |
| Temporal validation | 2013–2019 |

The terrain stage adjusts temperature, surface pressure and humidity; daily
precipitation, radiation, wind and OGGM outputs remain unchanged. The
precipitation multiplier applies to CWatM non-glacier precipitation. The
replay encoder copies encoded source values and checks the entire readback.
A new continuous simulation checks runtime input volumes and temperature,
reported outlet discharge, and integrated/absolute daily water-balance residuals.
Both discharge conventions are retained, but end-of-day remains the primary
historical scoring convention. Use simulated substep-mean discharge for water
volumes.

## Validated reference

| End-of-day metric | Calibration | Validation | Full 2006–2019 |
|---|---:|---:|---:|
| NSE | 0.8258 | 0.8271 | 0.8264 |
| KGE | 0.8713 | 0.8935 | 0.8833 |
| Bias (%) | −1.12 | −1.58 | −1.35 |
| Annual peak magnitude MAE (%) | 16.20 | 9.14 | 12.67 |
| Annual peak timing MAE (days) | 9.43 | 9.86 | 9.64 |

`config/production_5min_reference.json` holds parameters, provenance, aggregate
scores and binary64 SHA-256 fingerprints of both 5,113-day simulated series,
derived from the completed validation review. Individual observed values are
not included. Daily observation fingerprint is unchanged. Exact reference match
requires both simulated daily hashes, the input provenance and all reference
metrics. Independent source acquisition may produce different input bytes: it
can complete with `PRODUCTION_COMPLETE_REFERENCE_DIFFERS`, but cannot pass the
exact release gate. Do not change the reference hashes just to make a run pass.

## Outputs and release gate

- `results/5min/production/run/`: model settings, runtime log and daily budget.
- `results/5min/production/`: paired daily discharge, scores, monthly/annual
  budgets and authenticated summary.
- `results/5min/production/figures/`: six offline figure groups and manifests.
- `archives/5min_production_review.zip`: private review tables.
- `archives/5min_production_release_check.zip`: local verification summary.

`bash workflow.sh release-check` runs tests, the frozen historical sequence
with `--require-reference-match`, all six figure groups, and the final release
checks. It does not run the 30-minute model or recalibrate. Repeat after an
interruption: matching checkpoints are verified and reused; an incomplete run
is retained as `run.failed`. If inputs changed, inspect and preserve the old
stage before rebuilding. Do not delete climate/glacier datasets or move the
installed Conda prefix. Never publish the private review archive, raw WAPDA
files, generated results, credentials, installed environments or downloads.

Release to `main` only after `V0_2_5_PRODUCTION_RELEASE_CHECK_PASSED`; publish
an annotated `v0.2.5` tag without changing earlier tags. Git publication is
manual. A source-only test pass is not an integration pass.

## Scientific scope

Six of seven end-of-day validation targets are met; April–June bias remains
−30.28%. Persistent snow storage increases through validation. Synthetic
initialization is not actual 2001–2004 weather. The −1°C melt threshold is
empirical, not a literal physical snow-melting temperature. The holdout was
previously examined for earlier models, and the precise WAPDA reporting
convention is unconfirmed. Terrain adjustment, snow-cover dynamics, glacier
terminus routing and evolving glacier geometry are not independently validated.
Ten accepted glacier omissions, static geometry and the 2010 land-cover lookup
remain. No future climate or future flood claim is established by this release.
