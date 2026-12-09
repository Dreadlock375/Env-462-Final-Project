# Long-horizon ensemble acquisition

v0.3.0 is the frozen technical milestone. Independent satellite snow validation
is deferred; persistent snow storage, precipitation bias and geometry sensitivity
remain limitations. This acquisition does not change model parameters or authorize
long-horizon production.

Use `bash workflow.sh ensemble-acquire` to plan all five primary ISIMIP3b GCMs
and three SSPs; add `--fetch` to acquire them. `--model GFDL-ESM4 --scenario
ssp370 --fetch` acquires just the first full-horizon case. The other GCMs use
r1i1p1f1 except UKESM1-0-LL (r1i1p1f2). The historical batches (2001–2014) are
shared by all three SSPs within each model. Scenario batches span 2015–2100.
The existing four GFDL pilot batches are authenticated in place. No global files,
new ERA5 data or MODIS imagery are acquired.

Each server-side spatial cutout uses the original 20×27 regional 0.5° grid and nine
variables. A completed batch has a checksum receipt; invalid receipts fail closed.
A saved server job can be polled again on restart; incomplete ZIP transfers restart
only their own batch. An 8 GiB free-space floor applies. Interrupt with Ctrl+C and
resume with the same command. The full plan has 145 batches (1305 NetCDF files),
of which 4 batches are already expected locally. Raw size estimates exclude ZIP
compression, metadata and derived forcing. The server is contacted only with
`--fetch`. The review archive is `archives/5min_ensemble_acquisition_review.zip`.

Next: implement period-aware, per-model/scenario bias adjustment with explicit
change-signal and extreme diagnostics; generate forcing in bounded time blocks;
continue glacier and hydrology states with year-boundary conservation checks.
The v0.3.0 projection is fixed to 2020–2030 and must not be blindly reused for
other horizons. Keep all generated outputs ignored by Git. The 15 member runs
should be processed sequentially or in bounded batches, not kept simultaneously
in memory. Save daily outlet discharge, annual geometry, water budgets and
terminal states for flood and uncertainty analysis. Verify a full-horizon case
before scaling computation to all members.

## Bounded concurrent acquisition

Stop the old controller with Ctrl+C before applying the concurrency update.
`bash workflow.sh ensemble-acquire --fetch --jobs 4 --downloads 2` resumes the
saved regional jobs and fills the remaining slots. Four outstanding batch slots,
two simultaneous ZIP transfers and 30-second polling are the defaults. Each
worker has a separate HTTP session; NetCDF validation is serialized because
NetCDF/HDF5 is not assumed to be thread-safe. A slot whose request fails or remains
pending for 180 minutes retires for the current invocation; successful slots
continue with other batches. The process exits incomplete if any required batch
is missing. Use `--queue-timeout-minutes 30` for a shorter polling attempt.
Do not delete `job.json`; saved active jobs are prioritized and counted across
all scenarios. If a filtered invocation would exceed the outstanding-job limit,
resume the full ensemble with `--jobs 4`. Ctrl+C stops new requests and allows
in-flight HTTP reads to return or time out before the controller exits. The
receipt format, validation requirements and final archive are unchanged. Partial
ZIP transfers restart; complete batches are authenticated and reused. This
improves throughput only if remote workers are actually processing jobs.

Official original NetCDF files can be downloaded directly using the documented
`https://files.isimip.org/<path>` route and subset locally, but this transfers
global rather than regional data. Do not copy manually subsetted files into the
receipt tree without verification. HTTP byte-range access is a possible further
optimization; its availability and global file chunk layout must be checked
before relying on it. DKRZ access is another route for authorized participants.
