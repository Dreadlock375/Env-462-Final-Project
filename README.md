# Karakoram — historical OGGM–CWatM

Self-contained historical workflow for the provisional Besham Qila Upper Indus basin, 2005–2019. This release provides a provisional 5-minute historical model by default and preserves the frozen 30-minute scientific implementation and does not require any old scripts, W5E5 data, previous project, or previous environment. Future scenarios are not implemented yet.

## Installation

Requirements: Linux x86_64, system Python 3, Bash, Git, Git LFS, ordinary system libraries, curl, sufficient disk space (the extracted 5-minute data alone occupy about 95 GiB), and access to upstream data services. On Arch install Git LFS if missing (`sudo pacman -S git-lfs`). Place the original user-supplied WAPDA directory at `data/observations/wapda/original/WAPDA/`. Supply your own licensed CDS credentials in `.runtime-home/.cdsapirc` (mode 600). The additional observational archives can be kept under `data/observations/` but are not needed by this historical model.

From the project root at its permanent absolute path:

```bash
bash workflow.sh inputs verify-observations
bash workflow.sh rebuild-source
```

The default rebuild acquires pinned software, verifies WAPDA, obtains the coarse
static files needed for common ERA5 preparation and the 5-minute archive,
reconstructs the corrected fine catchment, and computes missing glacier series.
It runs the fine historical calibration and holdout evaluation without requiring
an earlier coarse glacier-production run. Existing matching stage outputs are
reused. See [resolution and release instructions](docs/RESOLUTIONS.md).

Use `bash workflow.sh rebuild-source --resolution 30min` for the original
coarse workflow, or `bash workflow.sh rebuild-reference` for its strict daily
reference replay. Fresh ERA5 acquisition may differ from the original mixed
CDS/ARCO data; exact daily reproduction is not guaranteed by a cold build.

## Individual operations

| Command (`bash workflow.sh ...`) | Operation |
|---|---|
| `inputs bootstrap` | Create or verify local software environments |
| `inputs acquire-static` | Acquire/verify the pinned model source and 141 coarse static maps |
| `inputs acquire-static5` | Acquire/verify the 5-minute spatial dataset |
| `inputs verify-observations` | Verify user-supplied WAPDA source files |
| `test` | Automated numerical, integrity and regression tests |
| `basin --fetch-rgi` | Reconstruct basin and glacier worklist |
| `observations` | Prepare daily WAPDA records |
| `acquire-climate` | Acquire original ERA5 hours |
| `prepare-climate` | Generate daily meteorological forcing |
| `glaciers --fetch-prepro --prune-gdirs --reproduce-omissions` | Pre-acquire glacier archives, then calculate offline |
| `export --accept-omissions` | Generate melt/rain/cover maps |
| `historical` or `historical --resolution 5min` | Fine historical run and figures (prepared inputs) |
| `historical --resolution 30min --repeat-calibration --require-reference-match` | Repeat original calibration and strict coarse regression |
| `release-check` | Test, verify local data and both historical reference results |

See `docs/INSTALLATION.md` for details and `docs/METHODOLOGY.md` for scientific assumptions. Do not move the installed Conda prefix. Do not delete the old project until the currently rebuilt results have passed the independent regression and input checks.

## Data access and publication

This source distribution does not include WAPDA observations or the raw climate,
static-map or glacier archives. Obtain the original WAPDA station CSV and
metadata. This historical reference configuration requires their
exact recorded checksums; other datasets are not automatically interchangeable.
The reference daily CSV contains simulated discharge only. A SHA-256 fingerprint
of the original observation sequence preserves the exact observation regression
check without redistributing individual measured discharge values. The two
observation-dependent tests skip if the original WAPDA data are absent; supply
the observations to run them. Neither a successful test suite with skips nor a
source-only checkout establishes a complete cold rebuild.

The model remains a historical research workflow with provisional basin
and glacier routing, fixed glacier geometry, and imperfect flood timing and
frequency.

Third-party software and datasets retain their respective licensing and access
conditions. Downloading this repository does not grant redistribution rights to
the original WAPDA records or upstream inputs.

## Visualizations

Generate reproducible historical figures from existing results without running
models or accessing the network:

```bash
bash workflow.sh visuals                         # default: 5 minutes, all groups
bash workflow.sh visuals hydrology --format png   # single fine group
bash workflow.sh visuals --resolution 30min all   # original coarse toolkit
```

See `docs/VISUALIZATION.md` for individual figure groups, input requirements,
scientific limitations and the ignored `archives/` folder for transfer ZIPs.

### Provisional 5-minute historical workflow

After the corrected fine routing, inventory and glacier production are prepared,
`bash workflow.sh historical5` performs the remap, coupling export, runtime pilot,
calibration, evaluation and figures in one resumable sequence. See
[the fine historical workflow](docs/HISTORICAL_5MIN.md). The same sequence is now the default for `historical`; `historical5` remains
an alias. Use `historical --resolution 30min` to select the coarse model.
