# Two passages that open at different heights

We raise the eastern wall of the [paired-overhang control](paired_overhang.md)
by 0.0390625 Å. The northern opening of the west wall now closes before
the northern opening of the east wall appears. The three probe-center
witnesses lie west of, between and east of the walls.

| Height (Å) | Pairs that connect in the horizontal section |
| ---: | --- |
| 2.812500 | None |
| 2.958984 | West and center |
| 2.968750 | None |
| 2.998047 | Center and east |
| 3.046875 | None |
| 3.085938 | West and center |
| 3.125000 | All three pairs |

DFND and the independent validator agree at all seven registered
heights. Below 3.046875 Å, the validator certifies that at least
one wall blocks the full transverse interval at **every** height.
It also certifies that the capped volume connects all three
witnesses. A continuous route crosses the west wall at 2.958984 Å,
changes height between the walls and crosses the east wall at
2.998047 Å. The DFN trace preserves both crossings and the rise.

## What the separator search reports

The east wall is recovered from its adjacent witnesses in the
registered window. The west search reports an unresolved plane
because the upper limit of 3.125 Å coincides with a critical
height on that plane. In a follow-up diagnostic, raising only
the search limit to 3.14453125 Å recovers both walls in their
respective adjacent searches and reproduces all six transition
heights. Using the two outer witnesses still leaves both walls
unresolved as end-to-end separators. An open gap on either wall
can connect the adjacent regions while an outer witness belongs
to a different piece of the same section.

{download}`Input settings <staggered_overhang_input_v1.json>` ·
{download}`Independent reference <staggered_overhang_reference_v1.json.gz>` ·
{download}`Recorded observations <staggered_overhang_observations_v1.json.gz>` ·
[Registered protocol](staggered_overhang_protocol.md).

```{toctree}
:hidden:

staggered_overhang_protocol
```
