# 5-minute basin routing: Pangong Tso correction

This is the first implementation stage, not a complete resolution switch. The
existing 30-minute workflow remains the default until the 5-minute meteorology,
glacier coupling and hydrology are implemented and validated.

Khan et al. (2014), *How large is the Upper Indus Basin? The pitfalls of
auto-delineation using DEMs*, doi:10.1016/j.jhydrol.2013.11.028, identifies natural
barriers separating Pangong Tso from the externally draining Indus catchment.
The project drainage diagnostic found the closest audited grid link to these
barriers is (672,3101) -> (672,3100), 0.628 km from the published sill locations.
Both tested Pangong lake cells route to the gauge through this link. Change
only the source LDD from westward (4) to an internal pit (5) in a derived copy.

Run `bash workflow.sh basin --prepare-5min-routing`. This is offline and uses
`data/cwatm/spatial/5min/routing/ldd.nc` and
`data/cwatm/spatial/5min/landsurface/topo/cellarea.nc`. It validates grid, source
edge, connectivity and audited areas, and generates the full-grid LDD, full-grid
mask, retained and excluded cell tables, and provenance report at
`data/processed/5min/routing/`. Existing outputs are checked before reuse.

Audit result: 2686 original cells (190222.692016 km2); 361 excluded cells
(25805.150504 km2); 2325 retained cells (164417.541512 km2). These are validation
fixtures, not criteria for selecting a link. The selected cut is physically
motivated and remains a coarse-grid approximation; nearby contributing terrain
may be misclassified at 5 minutes.

The original spatial maps remain unchanged. The official upstream-area map
(ups.nc) is not yet corrected. The 5-minute CWatM runtime must be audited for
use of this and other routing products before running. This stage does not
recompute glacier membership, prepare forcing, or run hydrological simulations.

## Fine glacier inventory

After routing preparation, run `bash workflow.sh basin --prepare-5min-inventory`.
This uses existing RGI62 sources, the corrected mask, exact 5-minute cell
edges and spatially indexed polygon intersections. Outputs go to
`data/processed/5min/basin/`. The original 30-minute worklist and outputs are
untouched. Shared IDs are potential reuse candidates, not evidence of matching
OGGM calculation provenance. Release locations are still provisional.
No climate remapping or simulation is started by this command.

## Fine-grid glacier production (development)

After the fine inventory is prepared, run:

```
bash workflow.sh glaciers --resolution 5min --audit-only
bash workflow.sh glaciers --resolution 5min --fetch-prepro --prune-gdirs
```

The audit checks reusable reports and daily checksums without downloading or
computing. Production acquires only missing archive groups required by pending
jobs, then runs offline. It retries the old reference omissions if in the fine
inventory; these are not automatically accepted. Failed glaciers are reported,
and production returns nonzero if any remain blocked. Repeat to resume.

The report at `results/5min/glaciers/historical/production_report.json` records
project-relative paths to verified whole-glacier results. Old series remain in
`results/glaciers/historical/`; new series are written to the fine output
folder. Neither coarse results nor their hashed numerical driver are modified.
The controller uses a scoped output binding to call that unchanged driver;
locks prevent simultaneous coarse and fine glacier production. On a cold
installation without coarse results, the fine worklist alone is sufficient.
Pruned OGGM source files are not rehashed for old outputs: their recorded
source hashes, archive version, numerical provenance and CSV hashes are checked.
This is a production stage only; fine coupling and hydrology are not enabled.

### Reviewed fine-grid source omissions

The initial fine production represented 99.9877117% of intersected glacier area.
To retry pending jobs and explicitly accept only the ten reviewed failures:

```
bash workflow.sh glaciers --resolution 5min --accept-known-omissions --prune-gdirs
```

The gate checks each ID, overlap area, failure type, completeness, and source
archive contents. It records archive SHA-256 and missing input names. It never
accepts a complete archive with failed extraction, other errors, or new blocked
IDs. Successful retries remain included. Original 30-minute output and numerical
driver are unchanged. The result is provisional and not independent validation.
