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

The current search recovers both walls in the registered window
and reproduces all six transition heights. On the west wall,
two sphere sections reach the footprint edge at exactly 3.125 Å,
the upper search limit. The sweep logs both contacts at the limit
and samples only positive-width bands in the open window. An event
whose height enclosure overlaps a limit and whose position remains
uncertain leaves the candidate unresolved.

The original run left the west plane unresolved in the registered
window and recovered it in a diagnostic window extending to
3.14453125 Å. That run remains available below. Using the two
outer witnesses still leaves both walls unresolved as end-to-end
separators. An open gap on either wall can connect the adjacent
regions while an outer witness belongs to a different piece of
the same section.

{download}`Input settings <staggered_overhang_input_v1.json>` ·
{download}`Independent reference <staggered_overhang_reference_v1.json.gz>` ·
{download}`Current observations <staggered_overhang_observations_v2.json.gz>` ·
{download}`Original observations <staggered_overhang_observations_v1.json.gz>` ·
[Registered protocol](staggered_overhang_protocol.md).

```{toctree}
:hidden:

staggered_overhang_protocol
```
