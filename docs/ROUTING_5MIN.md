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
