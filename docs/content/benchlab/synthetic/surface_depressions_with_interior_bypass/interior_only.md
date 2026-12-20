# A passage between disconnected walls

The [original control](index.md) has two routes along the wall and
an interior bypass. Here we pull the two depressions apart to test
what the DFN reports when only an interior connection remains.

## Geometry of the gap

We split the original floor into two banks and move each away from
the middle. Each bank keeps every atom surrounding its depression.
The nearest floor centers are 3.75 Å from the middle plane and
the expanded floor balls have radius 3.125 Å. The roof sites are
farther away from the plane. Every route between the depressions
therefore crosses a section where the probe center is at least
**0.625 Å away from the atomic wall**.

The full middle section is free, with an area of 37.5 Å². An
independent power-cell calculation places both depressions in one
finite region with one exterior opening. A checked polyline of
16.24023 Å connects them through the interior.

## What the DFN and the wall supports say

The analysis locates the lowest point on each wall bank, with
positive wall area from its four supporting atoms in the incident
DFN region. The two regions lie one crossing from the exterior
opening. A path of five crossings connects them and their
bottom-up groups join at depth zero. These graph measurements
also occur in the original case with wall passes.

To distinguish the two cases, we grow the expanded atomic balls by
the desired wall-layer thickness and check which balls intersect.
The support atoms of the two depressions stay in different groups
at zero thickness and at 0.50 Å. At 0.625 Å the groups
touch and the test leaves continuity unresolved.

| Wall-layer thickness (Å) | Result for the two banks |
| ---: | --- |
| 0 | The atomic wall supports are disconnected. |
| 0.50 | The wall layers are disconnected. |
| 0.625 | The expanded groups touch. A wall route needs further evidence. |

Python and Rust clipping agree on the same SciPy/Qhull mesh.
Here the connected probe-center region and the disconnected wall
are two measurements of the same geometry.

{download}`Input settings <interior_only_input_v1.json>` ·
{download}`Independent reference <interior_only_reference_v1.json.gz>` ·
{download}`Recorded observations <interior_only_observations_v1.json.gz>` ·
[Study protocol](interior_only_protocol.md).

```{toctree}
:hidden:

interior_only_protocol
```
