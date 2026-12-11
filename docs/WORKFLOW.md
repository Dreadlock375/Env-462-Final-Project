# Workflow and recovery

## Normal path

After satisfying [installation](INSTALLATION.md), use `bash workflow.sh rebuild --plan` to inspect the authoritative stage sequence, then `bash workflow.sh rebuild --jobs auto --budget-gb 50`. The controller is `karakoram/rebuild.py`; it locks the top-level run and checks stage receipts. Existing passing stage markers are discovery signals only; downstream controllers authenticate prerequisites. Failed stages stop the chain. Resume the same command on a matching partial installation; do not manually edit receipts to force progress. A completed ensemble is protected against another top-level run. If only reporting remains, use `verify` and `analyze`. `setup` is optional, not a second required acquisition.

## Stage interfaces (advanced)

| Stage | Command after `bash workflow.sh` | Technical detail |
|---|---|---|
| Fixed history | `rebuild-source` | [historical production](PRODUCTION.md), [routing](ROUTING_5MIN.md) |
| Single-glacier gate | `transient --fetch-prepro` | [transient coupling](TRANSIENT.md) |
| Coupling gate | `transient-coupling --jobs auto` | same |
| Basin transient history | `transient-basin --fetch-prepro --jobs auto` | same |
| All future raw batches | `ensemble-acquire --fetch` | [acquisition](ENSEMBLE.md) |
| Geometry audit | `future-prepare --audit-only` | [projection](ENSEMBLE_PROJECTION.md) |
| 2020 initialization | `future-initialize climate`, `future-initialize glaciers --jobs auto`, `future-initialize cwatm` | same |
| Pilot forcing/gate | `future-forcing all` | [forcing](ENSEMBLE_FORCING.md) |
| Pilot 2020–2030 | `future-project all --jobs auto` | [projection](ENSEMBLE_PROJECTION.md) |
| Full ensemble | `ensemble-run --compact --budget-gb 50 --jobs auto --fail-fast` | [production](ENSEMBLE_PRODUCTION.md) |
| Audit | `verify --retained` | [reproducibility](REPRODUCIBILITY.md) |
| Postprocessing | `analyze` | [analysis](ENSEMBLE_ANALYSIS.md), [outputs](OUTPUTS.md) |
| Figures | `figures all` | [unified figure toolkit](VISUALIZATION.md) |

The four GFDL pilot climate batches are acquired as part of the full acquisition plan. Do not fetch a second independent copy through the legacy pilot command. Historical glacier and hydrology processing run in their appropriate locked environments. Parallelism is resource-aware; see [parallel execution](PARALLEL.md). Long-running jobs and compact archives are resumed from verified receipts; full century states are not reset between blocks. The original pilot is part of the GFDL SSP3-7.0 member, not a sixteenth independent simulation.

## Existing installations

Use `status`, `verify --retained`, `test`, `analyze` and `figures` without restarting simulations. A source-only upgrade does not migrate or rewrite old numerical receipts. For a deep original checkpoint audit use the corresponding original source revision, not the new production controller. A partial old-generation coupling receipt requires a separate clean clone for new production. Preserve all data until a complete provenance review establishes what can be removed. Never delete compact archives, restart states, reports, or original inputs to resolve a checksum mismatch.

## Historical development interfaces

The old 30-minute calibration, sensitivity experiments and reference checks remain available for backwards compatibility where shared dependencies still exist. They are not part of the normal 5-minute rebuild. See earlier tags `v0.1.0`, `v0.2.0`, `v0.2.5`, `v0.3.0`, and `v0.4.0` for the original release instructions. Source migration/linking from another installation is retired. No old checkout is required for a fresh reconstruction.
