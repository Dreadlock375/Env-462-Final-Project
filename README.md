# Karakoram — Upper Indus OGGM–CWatM

v0.4.0 candidate: self-contained historical workflow for the provisional Besham Qila Upper Indus basin. The default is the frozen, terrain-corrected 5-minute production model, calibrated on 2006–2012 and evaluated on 2013–2019. Production uses five years of initialization (four synthetic replay years plus 2005), without repeating calibration searches. The original v0.2.5 configuration remains frozen; basin-wide transient historical coupling and one provisional GFDL-ESM4 SSP3-7.0 projection (2020–2030) are now implemented. See [transient release and reproduction](docs/RELEASE_V030.md). The full 15-member 2020–2100 ensemble is now implemented and locally production-audited; see [v0.4.0 scope and release gate](docs/RELEASE_V040.md).

## Start from scratch

Requirements: Linux x86_64, system Python 3, Bash, Git, Git LFS, ordinary system libraries, curl, sufficient disk space (the extracted 5-minute data alone occupy about 95 GiB), and access to upstream data services. On Arch install Git LFS if missing (`sudo pacman -S git-lfs`). Place the original user-supplied WAPDA directory at `data/observations/wapda/original/WAPDA/`. Supply your own licensed CDS credentials in `.runtime-home/.cdsapirc` (mode 600). The additional observational archives can be kept under `data/observations/` but are not needed by this historical model.

From the project root at its permanent absolute path:

```bash
bash workflow.sh inputs verify-observations
bash workflow.sh rebuild-source
```

The default rebuild acquires pinned software, verifies WAPDA, obtains the coarse
static files needed for common ERA5 preparation and the 5-minute archive,
reconstructs the corrected fine catchment, and computes missing glacier series.
It runs the frozen fine production configuration and holdout evaluation without requiring
an earlier coarse glacier-production run or any completed sensitivity experiments. Existing matching stage outputs are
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
| `basin --prepare-5min-inventory` | Prepare corrected fine basin and glacier inventory |
| `glaciers --resolution 5min --fetch-prepro --accept-known-omissions --prune-gdirs` | Pre-acquire fine glacier archives, then calculate offline |
| `export --accept-omissions` | Legacy coarse melt/rain/cover export; fine export is integrated in `historical` |
| `historical` or `historical --resolution 5min` | Fine historical run and figures (prepared inputs) |
| `historical --resolution 30min --repeat-calibration --require-reference-match` | Repeat original calibration and strict coarse regression |
| `release-check` | Test and verify the exact v0.2.5 fine daily reference and figures |
| `release-v030 --figures --local` | Audit existing transient and future outputs; regenerate private PNGs without model runs |
| `historical5-legacy` | Explicit v0.2.0 fine calibration reproduction (not production) |

See `docs/INSTALLATION.md` for details and `docs/METHODOLOGY.md` for scientific assumptions. Do not move the installed Conda prefix. Do not delete the old project until the currently rebuilt results have passed the independent regression and input checks.

## Data access and publication

This source distribution does not include WAPDA observations or the raw climate,
static-map or glacier archives. Obtain the original WAPDA station CSV and
metadata. This historical reference configuration requires their
exact recorded checksums; other datasets are not automatically interchangeable.
The legacy reference daily CSV contains simulated discharge only. The v0.2.5 reference contains hashes of both simulated daily series and aggregate metrics, not individual WAPDA values. Local paired observations and review archives are private. A SHA-256 fingerprint
of the original observation sequence preserves the exact observation regression
check without redistributing individual measured discharge values. The two
observation-dependent tests skip if the original WAPDA data are absent; supply
the observations to run them. Neither a successful test suite with skips nor a
source-only checkout establishes a complete cold rebuild.

The default historical reference uses fixed glacier geometry. The optional transient workflow evolves glacier geometry annually, with explicit fixed fallbacks and omissions. Both remain research workflows with provisional routing and imperfect flood reproduction. The full future ensemble is provisional, not a validated flood-risk assessment.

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

### Frozen 5-minute historical production

After the corrected fine routing, inventory and glacier production are prepared,
`bash workflow.sh historical5` performs the remap, coupling export, terrain
correction, initialization replay, frozen run, water-balance evaluation and figures
in one resumable sequence. See
[the fine historical workflow](docs/HISTORICAL_5MIN.md). The same sequence is now the default for `historical`; `historical5` remains
an alias. Use `historical --resolution 30min` to select the coarse model.

Run `bash workflow.sh release-check` before publishing v0.2.5; it requires exact daily reference and input matching. See [production and publication](docs/PRODUCTION.md) for configuration, known limitations and the Git release gate.

### Frozen long-horizon climate ensemble

Plan with `bash workflow.sh ensemble-acquire`; acquire with
`bash workflow.sh ensemble-acquire --fetch`. See [ensemble acquisition](docs/ENSEMBLE.md).
The v0.3.0 projection remains available for reproduction. Existing authenticated
production must not be rerun for postprocessing.

After all 15 members pass the production audit, run `bash workflow.sh ensemble-analyze`
for read-only postprocessing. Add `--diagnostics` for retained-state snow and
glacier diagnostics and empirical extremes, or `--diagnostics-archive PATH` to
reuse an existing diagnostic exchange. Then use `ensemble-report --analysis PATH
--diagnostics PATH` with the two exact output directories to consolidate 18 PNG
figures and a generated scientific summary. See [ensemble analysis](docs/ENSEMBLE_ANALYSIS.md).
