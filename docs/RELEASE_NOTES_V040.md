## Major additions

- Completed basin-wide transient OGGM–CWatM projections for 2020–2100 at 5-minute spatial resolution.
- Five ISIMIP3b CMIP6 GCMs across SSP1-2.6, SSP3-7.0 and SSP5-8.5, for a total of 15 ensemble members.
- Continuous glacier evolution and hydrological state propagation, with conservative annual geometry transitions and finite-ice safeguards.
- Resource-aware ensemble execution, resumable production and compact archival storage.
- Reproducible glacier retreat, peak-water, seasonal discharge and high-flow analyses, including empirical annual maxima and threshold sensitivity.
- Retained-state snow-storage diagnostics and individual glacier geometry anomaly attribution.
- Consolidated scientific reporting and 18 PNG visualizations.

## Verification

- All 15 ensemble members completed and passed the local production audit.
- All 443,775 daily discharge records, 1,215 annual hydrology records and 1,230 annual glacier geometry records verified.
- Production, analysis and diagnostic output integrity checks completed.
- All 135 retained spatial snow snapshots and nine flagged glacier-area jumps reconciled.
- All 220 automated tests passed, with no reported failures.
- The frozen v0.2.5 historical reference and v0.3.0 pilot are preserved.

## Known limitations

- Persistent high-elevation non-glacier snow accumulation remains physically unvalidated; historical April–June discharge underprediction persists.
- Synchronized annual area fluctuations among predominantly small glaciers remain unexplained.
- Climate forcing, precipitation bias adjustment, fixed spatial overlap weights, glacier release locations and finite-stock fallbacks introduce uncertainty.
- The WAPDA discharge averaging convention remains unconfirmed; five GCMs per scenario do not constitute a probabilistic ensemble.
- High-flow statistics are empirical; no validated long-return-period flood estimates, inundation or damage projections are provided.
- The model does not represent GLOFs, reservoir operation or irrigation demand. Local authentication does not establish an independent cold rebuild.

This release establishes the complete full-century ensemble workflow and its associated scientific analysis. The production ensemble is frozen. Future projections remain scientifically provisional and are not forecasts or a validated flood-risk assessment.
