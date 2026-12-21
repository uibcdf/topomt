# Finding a displaced separator from DFND

In the [previous overhang study](overhang.md), the position of
the dividing plane was supplied. Here we shift the wall column
and the overhang sideways by 0.9375 Å. We lower the overhang by
0.0048828125 Å so that it closes the northern passage earlier.
The search starts with two basin witnesses and a range of heights.

## Choosing the plane

The search compares parallel vertical planes. It proposes positions
from the midpoint of the witnesses, the atoms that contribute
positive wall area and the patch witnesses recorded along a finite
DFN route. It verifies the aperture events at each position and
looks for a complete closure between two open bands.

| Control | Planes tried | Result |
| --- | ---: | --- |
| Centered overhang | 2 | Recovers the plane at 0 Å. |
| Displaced overhang | 5 | Recovers the plane at 0.9375 Å. The basin midpoint is at 0.46875 Å. |
| [Detached wall banks](interior_only.md) | 3 | Abstains. The finite interior graph still connects both witnesses. |

The selected plane on the displaced wall reproduces three
independently calculated transitions.

| Event | Height (Å) |
| --- | ---: |
| The northern passage opens | 2.948523 |
| The overhang closes the last northern gap | 2.964430 |
| The southern passage opens | 3.074506 |

The northern passage closes about 0.00507 Å earlier than in the
centered control. The southern opening has the same height. The
independent reference checks the connectivity in five thin slabs.
At 3.046875 Å the slab is disconnected, while the volume below
that height remains connected through the earlier northern aperture.

The plane positions are inferred within one declared orientation.
Complete observations from Python and Rust clipping agree on the
same Qhull mesh.

{download}`Input settings <displaced_separator_input_v1.json>` ·
{download}`Independent reference <displaced_separator_reference_v1.json.gz>` ·
{download}`Recorded observations <displaced_separator_observations_v1.json.gz>` ·
[Study protocol](displaced_separator_protocol.md).

```{toctree}
:hidden:

displaced_separator_protocol
```
