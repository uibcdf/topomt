# Open U-shaped channel

Can DFND keep two mouths distinct when they lie on the same hull plane?
This control carves a U into a regular 3 Å argon lattice. The remaining
104 atoms have radius 1.88 Å. The probe radius is 1.4 Å.
{download}`Frozen PDB <input.pdb>`.

The original lattice spans $-9\leq x\leq 9$, $-4.5\leq y\leq 4.5$ and
$0\leq z\leq 12$ Å, with a 3 Å step along each axis. The bridge removes
sites at $z=3,6$ Å with $|x|\leq 6$ Å. The arms remove sites at
$z\geq 6$ Å with $|x|=3$ or $6$ Å. Both cuts affect only the inner rows
at $y=\pm1.5$ Å. The remaining sites have their exact lattice coordinates.

The arms rise along $z$ from a bridge at 4.5 Å to two openings on the upper
face at 12 Å. Their axes are at $x=\pm 4.5$ Å and $y=0$. The independent
checker verifies the two vertical segments and the connecting horizontal
segment against every atom. The full center-hull partition certifies one
free region with two distinct openings, both on the plane of the upper
face. The intact row at $x=0$ blocks passage across the middle of that face
at this probe radius.

The [system notebook](system.ipynb) shows the cross-section and the three
checked segments. The [DFND notebook](dfnd.ipynb) verifies one `Channel`
with two `Mouth` children and follows four native hull-face witnesses into
the two openings. The two apertures share a supporting plane and have
different source-face patches.
{download}`Reference summary <reference_v1.json>`.

## What changes when we open a side window?

Remove four atoms on the right face. Both arms can now reach the
new third mouth in three dimensions. If the probe has to stay at the
height of its target point, the left arm can reach only **0.8094%**
of the side window area. From the right arm the whole window is
accessible at the respective heights.

The [arm notebook](arm_support.ipynb) shows the small shared part
of the opening and follows a route through both turns. We count wall
and volume once in each part of the U, even when a route visits the
same part twice. Compare the original and modified upper arms above
6.084 Å. Volumes refer to the free space of the probe center.

| Model | Left arm (Å³) | Right arm (Å³) | Whole U (Å³) | Registered result |
| --- | ---: | ---: | ---: | --- |
| Original | 54.708 | 54.708 | 215.643 | One `Channel`, two `Mouth` children |
| Side window | 54.708 | 83.733 | 248.917 | One `Channel`, three `Mouth` children |

The whole U includes the lower connection and a narrow strip around
the arm split. The [predictions](arm_protocol.md) specify the cuts
and the independent checks. For offline use, keep the PDB and reference
summary above beside the {download}`arm notebook <arm_support.ipynb>`,
{download}`original profile <arm_original_v1.json.gz>` and
{download}`window profile <arm_window_v1.json.gz>`.

## Can we find the split without supplying its height?

In the [first-connection notebook](first_join.ipynb) we start at
the two upper mouths and lower a floor until the probe can cross.
Both models give a limiting height of **6.08308382 Å** above the
base, or a descent of **5.91691618 Å** from the top. Strict clearance
requires going just beyond that descent. Opening the side window
changes the right arm volume and leaves this limit unchanged.

The search selects the two anchor points from the upper face.
The [protocol](join_protocol.md) specifies what it may use.
The independent validator checks the connected and disconnected
ends of each interval in three dimensions. For offline use, save
the {download}`first-connection notebook <first_join.ipynb>` and
{download}`search and validation results <join_v1.json.gz>` beside
the original PDB.

See the [catalog U-shaped cut](../u_channel/index.md) for the case that
motivated this control.

```{toctree}
:hidden:

system
dfnd
arm_protocol
arm_support
join_protocol
first_join
```
