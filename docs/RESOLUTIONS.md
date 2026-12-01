# Historical resolutions and local release gate

The 5-minute historical model is operational and provisional. The validated
2005–2019 fine workflow uses the corrected Pangong drainage link and 2,325
active cells. Calibration selected `p60_s50_r20` using calibration-period peak
magnitude error only. Do not adjust it against the 2013–2019 holdout.

| Command | Purpose |
|---|---|
| `bash workflow.sh rebuild-source` | Default complete 5-minute rebuild from sources |
| `bash workflow.sh rebuild-source --resolution 30min` | Complete original coarse source rebuild |
| `bash workflow.sh rebuild-reference` | Strict original 30-minute reference replay |
| `bash workflow.sh historical` | Default fine historical workflow on prepared inputs |
| `bash workflow.sh historical --resolution 30min --require-reference-match` | Coarse historical evaluation and daily regression |
| `bash workflow.sh visuals` | Full fine figure toolkit (all six groups) |
| `bash workflow.sh visuals --resolution 5min release` | Compact original release figures and historical review ZIP |
| `bash workflow.sh visuals --resolution 30min all` | Coarse figures (or select an original figure group) |
| `bash workflow.sh diagnose --pilot` | Isolated historical process diagnostic integration check |
| `bash workflow.sh diagnose` | Three-case process and water-balance comparison; see [diagnostics](DIAGNOSTICS.md) |
| `bash workflow.sh release-check` | Tests, static verification, both cached evaluations, local reference checks |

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

Run `bash workflow.sh release-check` on the existing installation. It executes
tests, checks fine static inputs, verifies the original 5,113-day coarse
regression, reuses matching fine historical simulations and checks fine
calibration, aggregate reference metrics, provenance, pilot and figures.
The result is `archives/5min_release_check.zip`. The fine reference contains
only aggregate performance metrics, parameters and hashes (no daily WAPDA
series). This is not a separate exact daily-series fine regression because
the historical review archive did not contain that series. The release check
never commits or pushes Git changes. Review `git diff` and `git status` before
committing locally. Publish a stable milestone only after local verification;
never add private observations, credentials, downloads or generated results.

## Scientific interpretation

The fine holdout annual peak magnitude error is 8.02%, compared with 10.49%
for the coarse model; fine full-period bias is -16.03%, compared with -0.92%.
The finer model has a better physically supported catchment and better peak
magnitudes, not uniformly better performance. It uses the same native
0.25-degree ERA5 information, static glacier geometry, provisional polygon
release cells, ten documented source omissions, the available common soil
hydraulic parameters, and fixed 2010 land cover. The pilot does not establish
complete catchment water balance. This historical model is not validated for
future glacier evolution or future flood predictions; those require a separate
scientific workflow.
