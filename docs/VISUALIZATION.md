# Figure generation

The canonical 5-minute figure interface is `bash workflow.sh figures`. It uses
existing model outputs only, writes PNGs at 300 dpi, and does not launch models,
download data, modify observations, rebuild checkpoints or recalculate the
ensemble. Figure titles, units, axes, legends and comparison periods describe the
plotted data. Scientific warnings, provenance, assumptions, and omitted-input
notes belong in manifests, [methodology](METHODOLOGY.md) and scientific reports,
not in the image artwork.

```bash
bash workflow.sh figures --list
bash workflow.sh figures catchment
bash workflow.sh figures historical
bash workflow.sh figures future
bash workflow.sh figures all
```

`all` runs the three independent families in order. On a fresh rebuild the final
step generates all three groups after `analyze`. For an existing completed
installation use the figure command directly, not `rebuild` or a model command.
If future tables are absent, generate them once with `bash workflow.sh analyze`
(postprocessing only). Existing analysis and diagnostic receipts from v0.4.0 or
v0.4.1 remain valid inputs. The latest linked complete pair for the current
production report is selected by diagnostic report modification time (with path
as a deterministic tie-break). To select another authenticated pair:

```bash
bash workflow.sh figures future --analysis results/5min/future/ensemble/analysis/KEY --diagnostics results/5min/future/ensemble/diagnostics/KEY
```

Replace each `KEY` with its actual directory name. Both paths are required
when selecting explicitly; the command rejects mixed or unrelated receipts.
Existing PNGs are not required to regenerate future figures from authenticated CSVs.

## Output layout and integrity

```
results/figures/
  catchment/<content-key>/
  historical/<content-key>/
  future/<content-key>/
```

Each generation contains PNG files and `figure_manifest.json` recording every
read input's SHA-256, plotting-code hashes, output SHA-256, status and notes.
The figure command prints the exact generated path. The key covers the input and
code bytes. Files are rendered to a staging directory and only published after
input verification. An identical key verifies and preserves its existing images;
`--force` permits a separate generation with a PNG-content suffix, never
replacing a previous generation. The command still renders to staging before
checking the final key. Missing required inputs or checksum mismatches fail;
optional absent source files are noted. Older results and figures remain untouched.

## Catchment

- `catchment_overview`, `outlet_and_station`: corrected 5-minute domain and gauge.
- `catchment_routing`, `drainage_network`: corrected LDD directions and model drainage links classified by accumulated active-cell area (not surveyed river geometry).
- `drainage_audit`: Pangong Tso excluded cells versus retained cells.
- `resolution_comparison`: authenticated 30-minute versus corrected 5-minute grid boundaries, if the coarse catchment is retained.
- `elevation_map`, `hypsometry`: terrain elevation and area-weighted elevation distribution.
- `glacier_cover`, `represented_glacier_cover`, `release_cells`: RGI polygon overlap, represented coverage and assigned release cells.
- `glacier_outlines`: true local RGI outlines, when the shapefiles are available.

The figures use the prepared routing, inventory, glacier forcing and terrain
receipts. No external HydroBASINS overlay is assumed: it is not part of the
reproducible model inputs. Model-cell boundaries and assigned release points are
not surveyed drainage divides or glacier termini.

## Historical

Twenty primary comparison figures (ten each for end-of-day and daily-mean
simulated discharge): full, calibration (2006–2012) and validation (2013–2019)
hydrographs, monthly climatology, annual maxima, monthly bias, flow duration,
observed-versus-simulated scatter, evaluation metrics and annual peak errors.
The paired series is reconciled against the fixed production table and transient
budget receipt before plotting. Both conventions include the observed WAPDA
series; its reporting convention is unconfirmed. No optimization or calibration
search is rerun. Separate subdirectories contain observation completeness and
climatology, fixed historical storage and cumulative discharge, historical glacier
water inputs and ERA5 climate/terrain figures. Observed cumulative volume assumes
daily-mean records; glacier input is pre-routing water, not tagged outlet flow.

## Future

Nineteen PNGs: glacier area, dynamic ice volume, glacier melt, peak-water timing,
mean discharge, seasonal discharge, monthly discharge, historical comparison,
annual maximum discharge, annual peak month, high-flow frequency, threshold
sensitivity, empirical annual maxima, event severity/duration, snow storage,
spatial snow change, elevation-band snow change, glacier area/stock jumps, and
individual GCM/SSP changes. All five GCMs per scenario are retained. Shading is
minimum–maximum model spread, not confidence intervals; time windows and units
are stated on the appropriate plots. Peak melt includes on-glacier snow and ice
melt. Geometry uses January boundaries; discharge uses daily-mean records. No
return-level extrapolation is performed. Zero-event severity is undefined and
not plotted as a zero flood. See [ensemble analysis](ENSEMBLE_ANALYSIS.md).

## Legacy interfaces

The original `visuals` command remains available for the v0.2.5 historical release
gate and older 30-minute outputs, with explicit PDF options for backwards
compatibility. It shares the catchment and historical renderers; the earlier
`historical5-legacy` experiment remains a historical-only entry point. The
analysis, diagnostic and report controllers also use the shared future plotting
functions, so there is one source of plotting logic for the current ensemble.
Old scientific reports and their image checksums are preserved. Use `figures`
for normal work, not the legacy interfaces. No presentation-specific scripts or
manually prepared images are required.
