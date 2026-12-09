# Frozen ensemble analysis

After the completed production audit, run `bash workflow.sh ensemble-analyze`.
This command never launches OGGM or CWatM, downloads data, or changes existing
production outputs/checkpoints. It independently validates the calendar and annual
summaries, output checksums, controller fingerprints, and boundary stock ledger.
Results live in `results/5min/future/ensemble/analysis/<content-key>/`. The key
includes production report, analysis source and optional historical input hashes.
Repeated identical inputs verify and reuse outputs; changed inputs produce a new
analysis directory. Every figure is PNG. The analysis receipt records output hashes.

The optional historical paired table is read from
`results/5min/glaciers/transient/basin/comparison_daily.csv` if present. Override
with `--historical PATH`. Daily private observations are not exported. The historical
simulated daily-mean p99 and summary statistics are computed when available; the
paired table is hashed, not independently verified against raw WAPDA. The daily
averaging convention of WAPDA remains unconfirmed.

## Conventions

- Five GCMs per SSP. Scenario medians are medians of individual changes; min/max
  are model spread, not confidence intervals.
- Geometry: January 2020 to January 2101; dynamic and proxy stock separately.
- Daily mean discharge at Besham: 2021–2040 vs 2081–2100. Day-weighted means;
  annual maxima averaged by year. Seasonal month groups within each window.
- Peak water: maximum centred 11-year annual on-glacier melt mean, earliest tied
  maximum; edge maximum unresolved. Not net ice loss.
- Strict exceedance; three intervening non-exceedance days separate events.
  Windows analysed separately; crossing events can be truncated. Fixed thresholds
  10,000, 11,589, 13,000 and 15,000 m³/s, with historical p99 separately computed
  if available. These are not official flood warning thresholds.
- Empirical annual-maximum Weibull positions `(n+1)/rank`, by member and window.
  No GEV/GPD extrapolation. Event spans include short intervening gaps.
- Geometry changes >=5% are screening flags, not confirmed errors. Snow-water
  storage is aggregate, not observed. Retained-file inventory is presence only.

Spatial snow mapping and individual glacier attribution are available through the
read-only diagnostic extension below. No further full ensemble runs are necessary.

## Retained-state diagnostics and empirical extremes

Run `bash workflow.sh ensemble-analyze --diagnostics` to collect authenticated
local boundary states and selected compact glacier trajectories and analyze them.
To reuse a previously collected exchange, run
`bash workflow.sh ensemble-analyze --diagnostics-archive archives/5min_ensemble_diagnostics_review.zip`.
Both modes are read-only with respect to production. The local collector is tracked
source; its temporary exchange is removed from `archives/` after processing.
Output is stored separately under `results/5min/future/ensemble/diagnostics/<content-key>/`.
The key covers the exchange entry fingerprints, diagnostic source and base analysis
receipt. Existing results are verified before reuse.

- Snow: nine December snapshots per member (2019, 2030, then decade ends through
  2100). Reconcile cell SWE × non-glacier area against annual snow storage. Report
  net and positive storage changes, 500 m elevation-band totals and concentration
  of positive change above 5,000 m and in the highest-accumulating 10% of cells.
  These are model states, not observed snow cover or spatial August minima.
- Geometry: reconstruct nine flagged area changes using the same overlap factors
  and fixed-inventory area convention as production. Compare combined ice stock
  across endpoints because domain reclassification can change stock labels.
  Small glaciers are defined by whole-glacier start area <5 km²; contributions are
  fractions of changes aligned with the direction of the basin jump, not net change.
- Extremes: empirical annual-maximum curves, annual-peak month counts and event
  severity/duration, including zero-event windows (undefined severity is blank).
  No GCM pooling or extrapolated stationary return levels.
- All output maps and charts are PNG. The receipt records inputs, source hashes,
  output hashes and limitations. Exchange mode checks internal hashes and links
  to production, not the original checkpoint bytes; local collection authenticates
  those bytes. The elevation CSV is hashed but not tied to a terrain receipt here.

No reruns or recalibration are implied by the diagnostic flags.

## Consolidated report and figure set

After both analysis and diagnostics complete, pass their exact printed directory
paths to `bash workflow.sh ensemble-report --analysis PATH --diagnostics PATH`.
This command checks the production index, both derived manifests, their receipt
link and historical daily-mean comparison availability. It requires no raw climate
files, simulations, or additional acquisition. It copies the 13 authenticated PNGs
and creates five further figures: member changes, peak-melt timing, historical
comparison, threshold sensitivity and annual peak month. The timing distribution
uses the mean of the five within-member annual-peak shares, not pooled return levels.
`RESULTS.md` summarizes the authenticated tables with their comparison periods and
limitations. Outputs are content-keyed under `results/5min/future/ensemble/report/`.
Use explicit paths rather than choosing an arbitrary older analysis. The final
report remains provisional and is ignored by Git, like all generated outputs.
