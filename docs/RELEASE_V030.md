# v0.3.0 candidate — transient historical coupling and provisional projection

> Historical release record. For current installation and commands use [WORKFLOW.md](WORKFLOW.md). Do not execute old release-specific production commands on the frozen ensemble under newer source.

## Scope and scientific status

This candidate preserves the frozen v0.2.5 default (5 arc-minute historical
production, 2006–2012 calibration, 2013–2019 evaluation). It adds the completed
2005–2019 transient glacier experiment and 2020–2030 GFDL-ESM4 SSP3-7.0 technical
projection. The five-year historical initialization and frozen hydrological
parameters are unchanged. 30 arc-minute workflows remain legacy reproduction only.
The scientific controllers are kept byte-identical to the run receipts: do not
rewrite them to consolidate scripts, because cached provenance depends on their
SHA-256 fingerprints. The workflow is consolidated at the command/documentation level.

The original inventory contains 13,863 glaciers; 13,853 are represented, 10 omitted.
Historical: 13,849 transient, four fixed. Future: 13,789 ordinary dynamic,
42 irreversible extinction recoveries, seven previously extinct, eleven fixed
2020-domain fallbacks, four finite inventory-volume proxies. The latter 15 are
not included in the dynamic ice-volume totals. Extinction is a model policy,
not an observed disappearance. No future regrowth or new omitted glaciers are
accepted. Historical and projected dynamic volumes cover slightly different sets.

Validation is incomplete: independent snow-cover verification, persistent
summer snow accumulation, annual geometry sensitivity, static overlap and release
locations, and precipitation distribution/seasonal/extreme biases remain unresolved.
The 2013–2019 precipitation holdout has about +24.5% annual bias after adjustment.
One free-running GCM for eleven years is not a forecast, an ensemble, or a robust
flood-frequency estimate. Do not present this release as a validated 2100 projection.

## Audit the completed local run (no simulations or downloads)

Keep these private review ZIPs in `archives/`:

- `5min_transient_basin_review.zip`
- `5min_future_terminal_review.zip`
- `5min_future_restart_review.zip` (corrected, status NATIVE_RESTART_REGRESSION_PASSED)
- `5min_future_forcing_review.zip`
- `5min_future_glacier_pilot_review.zip`
- `5min_future_projection_review.zip`

```sh
bash workflow.sh test
bash workflow.sh release-v030 --figures
bash workflow.sh release-v030 --local --figures
```

Use `--restart-archive 'archives/5min_future_restart_review(1).zip'` if the
corrected archive has a different name. Use `--archives` to select another review
folder. The default audit checks ZIP CRCs, available recorded hashes, cross-stage
provenance, the five scientific source fingerprints, dates, inventory membership,
regression records, glacier coverage, both integrated water balances, discharge
consistency and storage transitions. Missing raw files are listed, not claimed verified.
`--local` additionally authenticates the local historical and future reports,
forcing/state files and per-glacier checkpoints using the existing controllers;
it reads many files and may take substantial disk I/O. It does not rerun models.
The audit checks provenance and conservation, not scientific predictive skill.
The original `release-check` remains the v0.2.5 reference regression command.

Results: `results/5min/release_v030/audit.json` and optional six PNG figures under
`results/5min/release_v030/figures/`. All remain ignored by Git. No plots or raw
WAPDA data are added to the source distribution. Audit status is
`V030_ARCHIVE_AUDIT_PASSED_PROVISIONAL`; a requested local check must also show
`LOCAL_OUTPUT_HASHES_PASSED` in the JSON before tagging. A failed audit is not
permission to delete or replace results. Preserve original review ZIPs.

## Reproduce from source

Use the pinned model environments and original licensed inputs described in the
README and historical production documentation. This sequence is explicit rather
than a new automatic launcher, to make download permissions and each scientific
verification gate visible. Run each line only after the previous stage passes.

```sh
bash workflow.sh rebuild-source
bash workflow.sh transient --fetch-prepro
bash workflow.sh transient-coupling --jobs auto
bash workflow.sh transient-basin --fetch-prepro --jobs auto
bash workflow.sh future-prepare --fetch-climate
bash workflow.sh future-initialize all --jobs auto
bash workflow.sh future-forcing all
bash workflow.sh future-project all --jobs auto
bash workflow.sh release-v030 --local --figures
```

For the current completed project, **do not run this sequence again**; use the
read-only audit instead. Acquisition commands require network access and appropriate
permissions. Later computation stages use existing caches. A cold build is not a
promise of exact-byte regeneration of external data; strict checks can stop it.
The documented recovery policies are restricted to the specific known failure IDs.
A new failure is not grounds to turn off a domain or conservation safeguard.

## Retention and future work

Keep native forcing, cached L3/L4 archives, all historical and projected glacier
checkpoints, original historical restart files, future `cwatm/initial_20301231.nc`,
`cwatm/state_2030-12-31.npz`, and the matching receipts. A future continuation
needs the 2031 geometry and the correct year-2030 hydrological cover before the next
area transition. For irreversible extinction cases the retained raw OGGM geometry
may include regrowth excluded by policy; the accepted policy/series, not the raw
geometry alone, determines the next state. Fixed fallback stock must also carry
forward without resetting. No beyond-2030 continuation controller is approved.

Do not remove diagnostic modules or older commands needed for reproducing the
frozen reference. All local inputs, outputs, caches, review ZIPs, private
observations, credentials and installed model environments remain Git-ignored.
Only code, tests, documentation and existing non-private reference configuration
should be committed. Before release, inspect the diff, run the local audit, and
review the limitations. The next development stage is independent historical
snow-cover assessment and improved climate-extreme validation before the
long-term CMIP6 ensemble.
