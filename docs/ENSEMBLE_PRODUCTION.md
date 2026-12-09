# Complete Upper Indus climate ensemble production (v0.4.0 development)

The study remains the 5-arcminute Upper Indus catchment upstream of Besham Qila.
This controller coordinates all five ISIMIP3b GCMs and three SSPs (15 members,
2020–2100); it does not change any climate or model equations, parameters,
spatial inputs, annual transition tolerances, extinction rules, or finite-stock
fallback limits. v0.3.0 and its already completed projections remain immutable.

## Starting conditions and reproduction

Use the project-local model environments and the v0.3.0 historical transient
states, exact CWatM restart, future forcing/pilot and 2020–2030 projection. The
existing `docs/RELEASE_V030.md`, `docs/TRANSIENT.md` and `docs/ENSEMBLE*.md`
document the underlying data and workflows. From a fresh checkout, follow those
prerequisites first: neither the historical observations, raw meteorology,
OGGM archives nor generated model states are tracked in Git. The following
requires the complete local climate acquisition receipt (145 authenticated
batches); raw climate is not downloaded by the production controller.

```bash
# Only if the complete climate acquisition is not already available:
bash workflow.sh ensemble-acquire --fetch --jobs 4 --downloads 2
# Run the project test suite before scientific production:
bash workflow.sh test
# Plan and execute all members:
bash workflow.sh ensemble-run --plan
bash workflow.sh ensemble-run --jobs auto
```

`ensemble-run` calls the existing member projection controller; the latter
already prepares missing native and fine-grid forcing automatically. Every
non-pilot member starts independently from the same verified January 2020
OGGM and December 2019 CWatM states. GFDL-ESM4 SSP3-7.0 retains the verified
2020–2030 pilot prefix, followed by the authenticated 2031–2100 blocks.
No other member inherits GFDL's climate or its later glacier or river state.
A fresh reproduction of GFDL uses the same pilot-prefix path and then the
same member controller; on this installation all eight blocks already exist.
The original `ensemble-forcing` and `ensemble-project` commands remain
available, including their individual member and checkpoint endpoint options.

## Selections and resumption

Default `--model all --scenario all` executes the full Cartesian ensemble. Use
space-separated lists to select several models/scenarios without editing code:

```bash
# All models, one SSP
bash workflow.sh ensemble-run --model all --scenario ssp126 --jobs auto
# One model, all SSPs
bash workflow.sh ensemble-run --model MRI-ESM2-0 --scenario all --jobs auto
# One member
bash workflow.sh ensemble-run --model IPSL-CM6A-LR --scenario ssp585 --jobs auto
# Four-member subset
bash workflow.sh ensemble-run --model GFDL-ESM4 MRI-ESM2-0 --scenario ssp126 ssp585 --jobs auto
# Authenticate completed members and regenerate ensemble tables without new runs
bash workflow.sh ensemble-run --index-only
```

Models: GFDL-ESM4, IPSL-CM6A-LR, MPI-ESM1-2-HR, MRI-ESM2-0, UKESM1-0-LL.
Scenarios: ssp126, ssp370, ssp585. One member at a time uses the existing
resource-aware parallel OGGM worker scheduler. The project-wide diagnostics
lock is shared with the member CLI: do not start other production controllers
simultaneously. The 2020–2030 block and each subsequent decade are checkpoints,
not independent physical simulations. Interrupt with Ctrl+C; rerun the same
command to authenticate previous results and resume only unfinished members.

An independent member failure does not prevent other selected members from
running by default; failed members are recorded and excluded from analysis.
A selection with incomplete members exits nonzero. Add `--fail-fast` to stop
on the first new member failure or a failed authentication of an existing
completed member. Shared prerequisite failures stop before launching members.
An existing complete report whose provenance fails is not automatically
replaced. Prior incomplete member failures are resumable. Preserve the
member-specific blocked archives and use the same selected command after
fixing the problem. `--index-only` does not simulate anything and exits
nonzero on failed authentication of an allegedly completed member.

## Reusing completed results

Every existing full-century member is discovered regardless of the requested
selection. Its combined report, forcing manifests and files, each block's
reports, maps, CWatM outputs and restart snapshots are authenticated through
the original controller's reuse checks. The GFDL pilot prefix additionally
uses its original individual-glacier authentication. The member review ZIP
is verified against the local report and all included checksums, with calendar,
annual-discharge/peak and stock-ledger cross-checks. Completed member summaries
and receipts are not rewritten. Use `--deep-audit` to also authenticate all
individual glacier outputs and their predecessor chains in every long-horizon
block (substantial disk I/O); the standard audit does not rehash every
individual glacier output in every completed block. No archived review alone
substitutes for the local full state chain. Retain the review ZIPs.

## Storage

Every individual glacier and completed block retains its checkpoint/state files.
This can require much more storage than the raw climate ensemble. No validated
scientific data or intermediate model states are automatically deleted. Check
`df -h .` and `df -i .` before starting the full ensemble. The original controller
checks an 8 GiB minimum reserve on the project filesystem; a member can still
exhaust storage during a block. Failure leaves completed checkpoints intact.

If a different mounted filesystem is available, optionally put **new** member
forcing and results directories there from the outset:

```bash
# Create the destination on an already mounted, sufficiently large filesystem.
# Replace this example with its real absolute path.
bash workflow.sh ensemble-run --jobs auto --storage-root /mnt/large-disk/indus-ensemble
```

The destination must already exist, be outside the repository and be on a
different filesystem. The controller creates per-member symlinks in the ignored
`data/processed/5min/future/ensemble/` and `results/5min/future/ensemble/` trees.
Existing data remain where they are; no automatic migration, deletion, or
adoption of unlinked directories occurs. The external filesystem must remain
mounted for subsequent runs and audits. Both filesystems are checked at member
start; the original per-block free-space gate still measures the project
filesystem, so independently monitor external capacity. Working directories,
raw climate, original reference states and review ZIPs remain in the project.
This option is not an archival/pruning policy and does not guarantee capacity.

## Final ensemble outputs

`results/5min/future/ensemble/production/` contains:

* `member_status.csv`: all 15 members, selection, completion/failure and receipt IDs.
* `daily_discharge.csv`: long format, with `model` and `scenario` columns, both
  daily-mean and end-of-day discharge retained; 443,775 rows for all 15 members.
* `annual_hydrology.csv`: 1,215 rows (81 per member), including annual peaks,
  glacier melt/rain, non-glacier precipitation and snow diagnostics.
* `annual_geometry.csv`: 1,230 rows (82 annual states per member, 2020–2101),
  including separate dynamic ice and fixed-stock proxies.
* `boundary_volume_reclassification.csv`: 105 rows (seven boundaries per member).
* `report.json`: global and selected completion counts, source/acquisition
  fingerprints, all included member report and review archive SHA-256 hashes,
  audit scope, row counts and index file checksums.

The index is rebuilt from **all** verified complete members, even when a subset
is selected. Missing members are never filled with zeroes. The consolidated
review archive `archives/5min_ensemble_production_review.zip` contains these
compact tables and the index; the detailed individual review archives are
retained separately. The index is updated after each member. Readers should
check `report.json` hashes before using its tables (report published last).
`ENSEMBLE_PRODUCTION_COMPLETE_PROVISIONAL` requires all fifteen complete
members; a successfully selected subset is not a complete ensemble.

## Release and scientific interpretation

Keep this code on `development` until all members have passed. Run
`bash workflow.sh test` and `bash workflow.sh ensemble-run --index-only
--deep-audit` for the final local release gate; verify that `report.json` reports
all 15 members complete and no failures. Keep the full acquisition and member
review ZIPs and the final ensemble index privately for reproducibility; all
large files, caches, environments, and generated output remain ignored by Git.
Publish the eventual v0.4.0 source with documentation, annotated tag and a
proper GitHub Release with substantive notes, and verify the release on GitHub.
Do not mark the release a prerelease solely because the scientific interpretation
remains provisional. No release is created by the production controller itself.

All existing uncertainties remain: provisional precipitation rank adjustment,
coarse climate grids, persistent summer snow, fixed spatial overlaps/release
locations, irreversible extinction and finite-stock fallbacks. The resulting
member spread is a five-GCM sample, not a formal confidence interval. Flood
return-period analysis, scenario comparisons and peak-water analysis use the
final complete ensemble and are not performed by this orchestration layer.

## Compact production (limited disk space)

Measured first member: 5.0 GiB derived forcing and 7.4 GiB additional
2031–2100 production, excluding the reused pilot. Fourteen more full-retention
members exceed a 50 GB additional allowance. Use one member at a time:

```sh
bash workflow.sh ensemble-run --compact --budget-gb 50 --jobs auto
# Same model/scenario selectors remain available, e.g.
bash workflow.sh ensemble-run --compact --budget-gb 50 --model MRI-ESM2-0 --scenario ssp126
```

This opt-in mode is intentionally destructive **only after a whole new member
passes its full local deep audit**. The GFDL-ESM4 SSP3-7.0 member and all shared
raw inputs, historical data, source code, pilot data and previous receipts are
protected. Before pruning, the controller creates and verifies an atomic
`archives/5min_ensemble_compact_<model>_<scenario>.zip` with the original
individual receipt bytes (base64, one per line in inventory order), exact
individual annual area/volume arrays and annual melt/rain/snowfall totals
(full-glacier units, before basin overlap weighting), forcing and map receipts,
and inventory. `annual_glaciers.npz` has `rgi_id`, `kind`, `years`, `area_m2`,
`volume_m3`, `annual_flux_m3` (melt, rain, snowfall). Original member review ZIPs,
forcing diagnostics, block summary CSVs, daily catchment budgets, transition
ledgers, CWatM restart files and ensemble tables remain. Only authenticated
individual glacier series/geometry/receipts and derived forcing/melt/rain
NetCDF payloads are removed. No unknown file or symlink is deleted.

Completed compact members are indexed from the durable compact receipt plus
original review and retained files. A deep audit of a compact member checks the
archived evidence; direct rehashing of deleted arrays requires regeneration.
This is computational reproducibility, not retention of every intermediate or
an immediately restartable OGGM terminal state beyond 2100. Original input
archives and pinned software must remain available. To regenerate a compact
member, use a separate fresh project workspace with those inputs and source;
do not delete its receipt or run the lower-level member controller over its
pruned tree. A crash during compaction is resumable: the compact receipt is
written and flushed before any deletion, and only matching remaining payloads
are removed on the next compact run.

Budget is measured in decimal GB. `production/compact_budget.json` records the
initial free bytes on the project filesystem, device, limit and 5 GB margin.
The supervisor polls disk growth every two seconds and interrupts the member
process group at the guard threshold (45 GB net additional usage for 50 GB),
while respecting the original 8 GiB free-space reserve. This is a conservative
software guard, not an atomic filesystem quota; other writers or sudden large
writes can defeat an exact bound. The original 2020–2100 model is unchanged.
Do not run other large writes concurrently. Compact mode stops on first
failure to prevent accumulation of incomplete member trees, and does not
support external storage/symlinks. Reuse the same budget on restart; no manual
removal of checkpoints or budget receipt. The first GFDL member is never pruned.
A complete member is retained until all 81 years pass, so peak storage depends
on member size and cumulative retained evidence; if the guard trips, inspect
before continuing. No exact final footprint is guaranteed before measurement.

`bash workflow.sh ensemble-run --index-only --deep-audit` includes both full and
compact members and labels the different audit scopes in the ensemble index.
