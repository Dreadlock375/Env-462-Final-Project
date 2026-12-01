# Historical resolutions and local release gate

The 5-minute historical model is operational and provisional. v0.2.5 uses
the corrected Pangong drainage link, 2,325 active cells and frozen terrain-corrected
configuration `L_C5_p725`. The previous `p60_s50_r20` model is retained as an explicit legacy reference. See [production](PRODUCTION.md).

| Command | Purpose |
|---|---|
| `bash workflow.sh rebuild-source` | Default complete 5-minute rebuild from sources |
| `bash workflow.sh rebuild-source --resolution 30min` | Complete original coarse source rebuild |
| `bash workflow.sh rebuild-reference` | Strict original 30-minute reference replay |
| `bash workflow.sh historical` | Default fine historical workflow on prepared inputs |
| `bash workflow.sh historical --resolution 30min --require-reference-match` | Coarse historical evaluation and daily regression |
| `bash workflow.sh visuals` | Full fine figure toolkit (all six groups) |
| `bash workflow.sh visuals --resolution 5min release` | Alias for all v0.2.5 figure groups |
| `bash workflow.sh historical5-legacy` | Explicit previous fine calibration workflow |
| `bash workflow.sh visuals --resolution 30min all` | Coarse figures (or select an original figure group) |
| `bash workflow.sh diagnose --pilot` | Isolated historical process diagnostic integration check |
| `bash workflow.sh diagnose` | Three-case process and water-balance comparison; see [diagnostics](DIAGNOSTICS.md) |
| `bash workflow.sh release-check` | Tests, frozen fine run, exact daily reference, local figure checks |

`historical5` remains a compatible alias for the fine historical sequence.
Low-level basin, native ERA5 preparation, glacier and export commands retain
their original semantics; they are used explicitly by the complete rebuild.
The native ERA5 processor still constructs coarse diagnostics, so both
spatial sources and the coarse inventory are needed on a clean 5-minute
rebuild. Coarse glacier production is not required. The existing fine
production report is not rewritten when already accepted: the export binds
its exact SHA-256. If input provenance changes, the program stops rather than
silently deleting derived data. A clean independently sourced rebuild can
produce different meteorological bytes and therefore different performance.

## Automatic fine static acquisition

The 143-file inventory and 59 runtime map hashes are pinned in
`config/spatial_5min_manifest.json` from the actual local historical review.
`bash workflow.sh inputs acquire-static5` verifies an existing extraction
without requiring the original ZIP. If missing, it resumes the official
IIASA FTP download (`cwatm_input_5min.zip`) in `archives/` and accepts the
archive only if its SHA-256 matches the audited archive. The public read-only
FTP account is documented by the upstream `iiasa/CWatM-Earth-30min` project;
no personal credentials are included. An optional alternate HTTPS or FTPS
archive URL can be provided via `CWATM_5MIN_MIRROR_URL`; the same archive hash
is required. No stable direct HTTPS mirror was independently verified, so
this is an explicit override, not a claimed working automatic mirror.
The download is resumable if the server supports ranges. A completed file
with an incorrect hash is retained for investigation, never extracted.

The extracted dataset occupies about 95 GiB, in addition to the compressed
archive and an 8 GiB extraction reserve. ZIP member names, sizes and types
are validated; extraction is staged and then atomically promoted. Existing
inputs are not overwritten. After verified extraction the original ZIP can
be manually deleted. Unused existing extracted files are checked by size,
not content hash; the 59 runtime map hashes and the complete ZIP hash are
stronger checks. No claim of independent cold acquisition is made until a
fresh download and rebuild actually pass. The official FTP may be unavailable
or may change its files; an alternate mirror must provide identical bytes.

## Review and publication

Run `bash workflow.sh release-check` on the existing installation. It checks
source tests, fine static and forcing inputs, exact daily discharge for both
conventions, the private WAPDA fingerprint, and the grouped figure manifests.
The result is `archives/5min_production_release_check.zip`. It does not run a
30-minute simulation. No observations or generated outputs are published by
this command. Keep local archives private and inspect staged files before Git
publication. A cold rebuild can differ in source bytes and is not certified
as an exact reference replay merely by completing the workflow.

## Scientific interpretation

v0.2.5 has validation NSE 0.8271, KGE 0.8935, bias −1.58%, mean annual peak
magnitude error 9.14% and mean timing error 9.86 days (end-of-day convention).
Six of seven screening targets are met; the April–June bias is −30.28%.
The five-year initialization is partly synthetic, and persistent snow storage
continues to increase. Static glacier geometry, provisional overlap routing,
known omissions and fixed land cover remain. Discharge validation does not
establish physical snow or future-climate validity. See [production](PRODUCTION.md).
