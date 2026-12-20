# A pass on a wall with noncoplanar centers

We raise one floor atom by 0.625 Å in the [asymmetric wall](wall_sweep.md)
and keep the same spherical probe. The floor atoms now sit at two
different elevations. The task is to find where the two main
depressions first connect as we raise a horizontal cut.

## Finding the pass

The lower cut has two pieces of area 3.71507 Å² each and two
isolated pieces of area 0.00159 Å² each. The search follows the two
larger pieces. As the cut rises, it finds their first connection
in a bracket narrower than 0.000001 Å. The predictor identifies
the exposed join of the two expanded atomic spheres that bound
the passage. A short segment across it is blocked below the
bracket and clear above it. Its ends belong to the two pieces
being followed.

The pass is between atoms 6 and 7, at $x=0$, $y=2.08970$ Å and
height **2.948523 Å**. Both atoms contribute positive wall area
in the affected region of the full DFN. The circle geometry in the
middle section gives the same location independently. The southern
pass opens later, at a limiting height of 3.074506 Å.

## Checking the volume below each cut

| Cut height (Å) | Apertures through the middle plane | Main depressions |
| ---: | ---: | --- |
| 2.81250 | 0 | Separate |
| 2.96875 | 1 | Connected |
| 3.08594 | 2 | Connected |

The independent power-cell validator checks each of these clipped
three-dimensional volumes. The first cap contains four free
pieces, including the two main depressions. The full hull has one
finite wet region and one exterior opening. The section measurements
and the localized pass agree for both DFND clipping backends.

This case uses a rectangular footprint and a height interval where
each free cut contains the earlier cuts projected into the same
plane. That condition makes the first connection searchable by
bisection.

{download}`Input settings <raised_wall_input_v1.json>` ·
{download}`Independent reference <raised_wall_reference_v1.json.gz>` ·
{download}`Recorded observations <raised_wall_observations_v1.json.gz>` ·
[Study protocol](raised_wall_protocol.md).

```{toctree}
:hidden:

raised_wall_protocol
```
