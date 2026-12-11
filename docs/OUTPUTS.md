# Outputs

All outputs are local and Git-ignored. Preserve their receipts together with their data. Historical figures use PNG by default; the original production reference is preserved separately.

| Path relative to project root | Content |
|---|---|
| `results/5min/production/` | Fixed historical scores, paired daily series, annual peaks, budgets and report |
| `results/5min/glaciers/transient/basin/` | Historical dynamic geometry, daily comparison and CWatM receipt |
| `results/5min/future/initialization/` | Terminal OGGM geometry and native CWatM restart |
| `results/5min/future/ensemble/production/` | Member status, daily discharge, annual hydrology, annual geometry, boundary reclassification and report |
| `results/5min/future/ensemble/analysis/<key>/` | Member/scenario, seasonal/monthly, events, empirical maxima, historical comparisons and geometry screening |
| `results/5min/future/ensemble/diagnostics/<key>/` | Snow state/elevation maps, flagged glacier contributions, event severity and peak month |
| `results/5min/future/ensemble/report/<key>/` | RESULTS.md, report.json and 18 PNG figures |
| `results/figures/<family>/<key>/` | Canonical catchment, historical and future PNG collections with input/output manifest |
| `archives/` | Compact production evidence, review exchanges and temporary patches |

Production has 443,775 daily rows (29,585 per member), 1,215 annual hydrology rows and 1,230 annual geometry rows for a complete ensemble. Daily discharge is m³/s; volume fluxes/storage are m³; glacier area m² and ice volume m³; units are encoded in column names. Geometry year is the January boundary, not December discharge year. Reports record source and output hashes. Derived analysis keys depend on inputs and source code; different keys can coexist. Verify and reuse matching outputs rather than replacing the frozen production. See [analysis](ENSEMBLE_ANALYSIS.md) for details and [visualization](VISUALIZATION.md) for the unified figure families and regeneration commands.
