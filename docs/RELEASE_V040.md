# v0.4.0 — frozen 2020–2100 ensemble

> Historical release record. For current installation and commands use [WORKFLOW.md](WORKFLOW.md). Do not execute old release-specific production commands on the frozen ensemble under newer source.

## Scope

The default historical reference remains the v0.2.5 fine model; v0.3.0 transient
historical and 2020–2030 pilot commands remain available. This release adds the
five ISIMIP3b GCMs (GFDL-ESM4, IPSL-CM6A-LR, MPI-ESM1-2-HR, MRI-ESM2-0,
UKESM1-0-LL) crossed with SSP1-2.6, SSP3-7.0 and SSP5-8.5. Historical calibration
and holdout are 2006–2012 and 2013–2019. The study covers the corrected 2,325-cell
5 arc-minute catchment upstream of Besham Qila (164,417.54 km²). The full-century
workflow uses continuous hydrological states and annually updated glacier area;
see ENSEMBLE_FORCING.md, ENSEMBLE_PROJECTION.md and ENSEMBLE_PRODUCTION.md for
forcing, stock handling, finite proxies, omissions and restart conventions.
The five production controller source fingerprints must remain byte-identical.
Do not reformat or refactor them after production; postprocessing is separate.

The local production audit reported all 15 verified members, with 443,775 daily
outlet records, 1,215 annual hydrology records and 1,230 annual geometry records.
Fourteen members retain compact evidence; the first GFDL SSP3-7.0 run retains its
uncompacted checkpoints. This establishes authenticated local outputs, not an
independent cold rebuild. No further full ensemble run is required for release
of the frozen research workflow.

## Read-only reproduction and release gate

With the existing private outputs, run:

```sh
bash workflow.sh test
bash workflow.sh ensemble-run --index-only --deep-audit
bash workflow.sh ensemble-analyze --diagnostics-archive archives/5min_ensemble_diagnostics_review.zip
# Or use --diagnostics instead to authenticate original local retained states.
# Use the exact two directories printed by the analysis command:
bash workflow.sh ensemble-report --analysis PATH_TO_ANALYSIS --diagnostics PATH_TO_DIAGNOSTICS
```

Expect ENSEMBLE_PRODUCTION_COMPLETE_PROVISIONAL, ENSEMBLE_ANALYSIS_COMPLETE_PROVISIONAL,
ENSEMBLE_DIAGNOSTICS_COMPLETE_PROVISIONAL and ENSEMBLE_REPORT_COMPLETE_PROVISIONAL.
A complete local test log and reviewed report are required before publication;
record any skips. Never use the non-index-only ensemble command for this gate.
The report generates a scientific summary and 18 PNGs. Review the summary and
receipt, and retain the local production/analysis/diagnostic receipts. Do not
commit generated results, exchange archives, raw WAPDA records, or credentials.
Publish a versioned GitHub Release, not just a Git tag. The scientific
limitations below remain unresolved and must be documented in the release notes.

## Scientific interpretation and limits

The frozen outputs project retreat in all 15 members; the scenario median area
changes are approximately -17%, -43%, -55%, and dynamic ice volume changes
-23%, -57%, -69% (January 2020 to January 2101). Late-century mean daily discharge
relative to 2021–2040 changes by approximately +1%, +12%, +23%; mean annual
maximum daily-mean discharge changes by -3%, -4%, -6%. These are medians of
individual changes, not changes between ensemble medians. Fourteen members have
lower typical annual maxima; this does not establish reduced flood risk or rule
out rare severe events. Peak melt refers to the 11-year smoothed on-glacier
snow plus ice melt, not net ice wastage. Five GCMs per SSP are not a probability
sample. Use the generated report for exact values and ranges.

Historical April–June discharge underprediction remains substantial. Future
persistent non-glacier snow-water storage is concentrated at high elevations,
with median net December storage increases of about 69, 36 and 21 km³ by
2100. No independent spatial snow observations were used to validate these
states; conservation alone cannot establish correct water partitioning. Nine
flagged glacier area jumps involve thousands of predominantly small glaciers,
with considerably smaller changes in combined stock. The physical/numerical
mechanisms are unconfirmed. Do not claim the diagnostics corrected either issue.
The frozen ensemble quantifies these uncertainties but does not resolve them.

The WAPDA averaging convention is not confirmed; future and historical simulated
comparison uses daily means, while historical evaluation used end-of-day flow.
Empirical high-flow analyses use 20-year windows and declustered fixed thresholds;
no stationary 50- or 100-year return-level extrapolation is claimed. Glacier
release cells and static inventory overlap remain provisional; the model does
not route separately tracked glacier source water to the outlet. Results are
not GLOF, inundation, reservoir operation, water demand or damage projections.
