# Which pass opens first when the wall changes?

The [first study](index.md) traced two known wall passes and an interior
bypass. Here the analysis locates the basins and passes from the
wall atoms of the same wet component.

We moved the northern row of the floor and its two roof sites by
0.625 Å. The probe still has radius 0.9375 Å. In both inputs we
use the wall formed by the upper envelope of the expanded floor
balls. We follow the connected low parts of this surface while
raising a horizontal cut. The two lowest parts identify the basin
floors. Their first connection gives the wall pass height.

| Input | Basin centers in the footprint (Å) | First pass positions in the footprint (Å) | First pass height (Å) |
| --- | --- | --- | ---: |
| Symmetric floor | $(\pm2.5,0)$ | $(0,\pm1.25)$ | 2.86411 |
| Northern row moved | $(\pm2.5,0.5625)$ | $(0,1.5625)$ | 2.70633 |

The symmetric floor has two equally low passes. Both survive the
analysis of the tie. In the modified floor the northern pass is
lower and the two basin floors also move north. The southern pass
still opens at 2.86411 Å, after the two basins have already joined.

## Independent check below three heights

The power-cell validator checks whether a probe can travel between
the basins while keeping its center below a stated height. It
uses the full three-dimensional space under the cut. A section
through the middle of the wall shows how many apertures are available.

| Cut height (Å) | Symmetric floor | Northern row moved |
| ---: | --- | --- |
| 2.61719 | Separate, no aperture | Separate, no aperture |
| 2.79297 | Separate, no aperture | Connected, one aperture |
| 2.87109 | Connected, two apertures | Connected, two apertures |

The cuts confirm the predicted order. At 2.79297 Å the single
northern aperture has area 0.01360 Å². The exact pass heights
describe the limiting contact on the wall. Strict center passage
occurs above that limit.

Both DFND clipping backends recover positive wall area for the
atoms supporting the inferred passes. The search uses a declared
wall given by a height over a planar footprint. Its result is a
location and a height on that wall.

{download}`Variant settings <asymmetric_input_v1.json>` ·
{download}`Independent reference <wall_sweep_reference_v1.json.gz>` ·
{download}`Recorded observations <wall_sweep_observations_v1.json.gz>` ·
[Study protocol](wall_sweep_protocol.md).

```{toctree}
:hidden:

wall_sweep_protocol
```
