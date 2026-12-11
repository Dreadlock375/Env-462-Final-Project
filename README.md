# Upper Indus OGGM–CWatM Coupling

A reproducible research workflow coupling evolving glaciers (OGGM 1.6.3) to distributed hydrology (CWatM) at 5-minute resolution upstream of Besham Qila. It reconstructs 2005–2019 historical hydrology, initializes 2020 states, and projects daily discharge and glacier geometry through 2100 for five CMIP6 models and three SSPs. The existing v0.4.0 ensemble is the frozen production reference, not a validated flood-risk forecast.

## Installation

Linux x86_64, Bash, Python 3.10+, Git, Git LFS, curl, GNU utilities, internet access, sufficient RAM and disk. Clone into a permanent writable directory; do not move the installed Conda prefix. A working installation used about 121 GiB of input data and 23 GiB of results, excluding environments and archives; allow at least 200–250 GiB initially and monitor peak storage. The compact ensemble budget is additional, not total disk capacity.

1. Supply these two original WAPDA files (the current reference checks their exact hashes):
   - `data/observations/wapda/original/WAPDA/Cleaned_Data/SWHP_discharge/Indus_at_Besham_Qila_daily_discharge.csv`
   - `data/observations/wapda/original/WAPDA/Cleaned_Data/metadata/stations.csv`
2. Obtain CDS access, accept the required ERA5 terms, and place your credentials in `.runtime-home/.cdsapirc` (mode `600`), or use `CDSAPI_RC`. Do not commit credentials.
3. From the repository root:

```bash
bash workflow.sh rebuild --plan
bash workflow.sh rebuild --jobs auto --budget-gb 50
```

The first command prints the sequence only. The second is the independent cold-rebuild entry point: it acquires pinned software, static maps, RGI, OGGM archives, ERA5 hourly/geopotential and ISIMIP3b data as needed, runs the historical and future stages, and generates verified analysis and PNG reports. `setup` is an optional historical input checkpoint before computation. No separate scientific input archive or old installation is intended to be required. Upstream availability and licensed access are prerequisites; a complete independent cold run of this consolidated workflow has not yet been demonstrated. Exact reproduction of the original ERA5 bytes is not guaranteed. The current catchment and observation schema are fixed; arbitrary catchments and alternative discharge datasets are not supported yet.

## Existing production installation

Do **not** run `rebuild` on the completed ensemble. It refuses an existing completed production receipt. Use:

```bash
bash workflow.sh test
bash workflow.sh status
bash workflow.sh verify --retained
bash workflow.sh analyze
bash workflow.sh figures all
```

`verify` checks consolidated output bytes, calendars, member tables and original controller fingerprints; `--retained` adds member receipt/archive hashes. It is not a replay or raw-checkpoint deep audit. `figures` renders the three figure families from existing data, without running either model. `analyze` is postprocessing only; it writes new content-addressed derived outputs and may reuse an authenticated diagnostic exchange via `--diagnostics-archive PATH`. Old production fingerprints remain unchanged. Full v0.4.0 deep verification belongs to its original source revision, preferably a separate source-only checkout for inspection, not switching controllers mid-run.

| Command | Purpose |
|---|---|
| `setup` | Install and prepare historical inputs |
| `rebuild --plan` | Display ordered stages without model execution |
| `rebuild` | Execute or resume matching independent stages |
| `status` | Inspect stage receipt states (not validation) |
| `verify [--retained]` | Consolidated integrity checks |
| `analyze` | Complete scientific postprocessing and reporting |
| `figures [catchment\|historical\|future\|all]` | Regenerate publication PNGs from existing outputs |
| `test` | Regression and unit tests |
| `resources` | Inspect compute capacity |
| `help` | Command overview |

## Documentation

- [Installation and data acquisition](docs/INSTALLATION.md)
- [Workflow, restart and troubleshooting](docs/WORKFLOW.md)
- [Scientific methodology and limitations](docs/METHODOLOGY.md)
- [Outputs](docs/OUTPUTS.md)
- [Unified figure generation](docs/VISUALIZATION.md)
- [Reproducibility and verification](docs/REPRODUCIBILITY.md)
- [Sources, provenance and licensing](docs/SOURCES.md)
- [Change history](CHANGELOG.md)

Detailed stage specifications are linked from the workflow guide. Generated inputs, outputs, environments, credentials and archives are ignored by Git; permanent code and tests remain tracked. Compact archives are scientific evidence, not disposable temporary files. See [reproducibility](docs/REPRODUCIBILITY.md) before cleaning any local files.
