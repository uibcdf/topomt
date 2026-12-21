# Inferring the direction and lean of a wall

The [restricted search](inclined_overhang.md#recovering-the-planes-from-the-wall)
receives the horizontal direction of the wall. Here triples of
wall atoms propose the direction, inclination and position
together. Only the two basin witnesses and the height window
are supplied to the search. We mix horizontal rotation and
vertical lean in two overhang columns with different offsets
and retain the earlier controls with one angle at a time.

| Wall | Inferred plane with coordinates in nm | Verified planes / proposed |
| --- | --- | ---: |
| Mixed | `8x + 2y + z = 3/4` | 1 / 41 |
| Reserved mixed | `8x − y − z = 7/8` | 1 / 38 |
| Horizontal rotation | `4x + y = 3/8` | 1 / 40 |
| Vertical lean | `8x + z = 3/4` | 1 / 41 |

For each candidate, the supporting atoms first have to close
the line at the bottom of the window. The sweep then includes
all the atoms and checks which gaps share a region with both
basin witnesses. In the mixed walls, one gap at about
**3.056641 Å** reaches only the western basin in one model
and only the eastern basin in the other. Independent power-cell
certificates also separate the two witnesses at that height.

Both mixed planes reproduce their three independently
calculated contacts and all five registered section states.
Throughout the search window, the horizontal lines on each
accepted plane reach the same two sides of the box.

{download}`Input settings <spatial_separator_input_v1.json>` ·
{download}`Independent reference <spatial_separator_reference_v1.json.gz>` ·
{download}`Recorded search <spatial_separator_observations_v1.json.gz>` ·
[Registered search protocol](spatial_separator_protocol.md).

```{toctree}
:hidden:

spatial_separator_protocol
```
