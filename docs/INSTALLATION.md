# Installation and acquisition

Use Linux x86_64 with Python 3.10+, Bash, Git, Git LFS, curl, GNU utilities and the system libraries required by the locked environments. The project installs Miniforge 26.9.4-2 locally using a verified installer, then explicit Linux-64 Conda package locks (including package MD5 values), pip-only pinned versions and distribution checks in `config/locks/`. Pip wheel hashes and host libraries are not locked. The model environments are OGGM Python 3.13 and CWatM Python 3.12. Do not relocate their prefixes. Incomplete installations fail rather than being overwritten.

Supply only the two original observation files listed in [README](../README.md). `bash workflow.sh inputs verify-observations` checks them before expensive acquisition. This release still requires exact WAPDA station CSV and metadata checksums in `config/project.json`. Place licensed CDS credentials in `.runtime-home/.cdsapirc`, `chmod 600` that file, and accept the ERA5 dataset terms. `CDSAPI_RC` can select another credentials file. The workflow uses project-local HOME/cache paths; never publish credentials or private observations. Internet access to upstream servers and sufficient storage are external requirements.

`bash workflow.sh setup` installs the environments, verifies observations, obtains static inputs and builds the historical climate and inventory prerequisites. It does not perform glacier production or hydrological runs. Alternatively start directly with `bash workflow.sh rebuild`.

| Input | Automatic acquisition | Verification |
|---|---|---|
| Miniforge and environments | `inputs bootstrap` | Installer SHA-256, explicit locks and distribution versions |
| CWatM source and coarse maps | `inputs acquire-static` | Pinned Git revision and captured static-map SHA-256 manifest |
| 5-minute CWatM maps | `inputs acquire-static5` | Extracted file manifest and routing inputs |
| RGI 6.2 and OGGM auxiliaries | `basin --fetch-rgi` | Inventory/coverage and source checks |
| Hourly ERA5 and surface geopotential | `acquire-climate` | Request receipts, hashes, temporal/spatial validation |
| OGGM L3/L4 glacier archives | Historical and transient stages with `--fetch-prepro` | Required groups, per-glacier provenance and omissions gates |
| ISIMIP3b regional climate | `ensemble-acquire --fetch` | Per-batch receipt, dates, variables, grid and SHA-256 |

The coarse static maps remain necessary for shared basin/native ERA5 preprocessing. No coarse glacier production run is needed for a cold 5-minute reconstruction. The 5-minute static archive is large (roughly 96 GiB extracted). Allow headroom for download and extraction, environments, forcing, checkpoints and derived maps. An 8 GiB free-space floor applies to several stages; `--budget-gb 50` controls additional compact ensemble storage (decimal GB). A budget failure is a stop condition, not permission to delete authenticated data. Existing valid inputs are reused; mismatched receipts or missing outputs fail closed. Exact upstream static inputs are required; new ERA5 acquisition may legitimately differ from the original mixed CDS/ARCO bytes. No upstream download or clean full installation has been independently exercised in the consolidation test environment.
