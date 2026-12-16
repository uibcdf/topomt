# How much of a side window can both arms use?

**Prediction fixed before partitioning the U, 16 December 2026.**
Keep the 1.4 Å probe and the [original 104 sites](index.md).
In a second model remove PDB serials 92, 93, 97 and 98. These four
atoms have $x=9$, $y=\pm1.5$, $z=6,9$ Å. Keep all surviving atom IDs,
the original hull, positive clearance and the received binary64 nm
coordinates. All lengths below are in angstroms.

## A split that the geometry predicts

On a horizontal plane follow the probe center from either arm at
$x=\pm4.5$, $y=0$. Use $a=1.5$, expanded radius $R=3.28$ and
$h=\sqrt{R^2-a^2}$. At height $3+h$ the right window begins to open.
At $9-h$ the inner row across $x=0$ first blocks passage between
the arms. At $12-h$ the window closes. The three heights were
established in the earlier section experiment. Here we predict the
effect on volumes, walls and free hull area.

Clip the original system to the part above a horizontal plane.
Keep all atoms, including centers outside that part. At 6.083 Å
expect one connected region containing both top windows. At 6.084 Å
expect two, each with its own top window. The side window remains
accessible from the right. Check the upper volumes by connected
region against the independent validator. Do not count any artificial
cut as an opening of the original U.

Below the split, the open part of the side window is reachable from
both arms **at the height of each point**. Above it, only the right
arm has this access. In the full three-dimensional space both arms can
reach the entire window. The original U has only the two top mouths.
The variant has three. Adding the window cannot change the top areas
or the left arm above the split. No removed sphere reaches $x\le0$,
and each removed site has a retained site with the same $x,y$ at
the top, closer to every point on the top plane.

## A direct check on the narrow part of the window

At $x=9$ from the onset to 6.084 Å, the two sites at $z=3$,
$y=\pm a$ bound the central gap. The outer rows at $|y|=4.5$ cover
the rest of the face beyond the two disks. For $u=z-3$ the free width
is $2(a-\sqrt{R^2-u^2})$. Integrate this width from $h$ to the chosen
upper value of $u$ using the following primitive.

$$
2au-u\sqrt{R^2-u^2}-R^2\arctan\left(\frac{u}{\sqrt{R^2-u^2}}\right).
$$

Compare both bracketing areas with the partition. Bound the part
reachable from both arms by including the uncertain strip first in
neither arm and then in the shared area. Preserve uncertainty in its
ownership even with accurate integrals.

## Accounting along the path

Start at the left top opening. Travel via $(-4.5,5.1)$,
$(-3.9,4.5)$, $(3.9,4.5)$ and $(4.5,5.1)$ in $(x,z)$ on $y=0$.
End at the right top opening. At $z=4.8$ the cut bisects each bevel.
We expect two disjoint visits to the same part immediately above
the bridge. The arc between those visits has length
$7.8+0.6\sqrt{2}$ Å. Reversing the route must reverse visits and
preserve each length. Count the shared space only once.

Start with cuts at 6 and 6.25 Å. Leave the space in between unassigned
to either arm. Split the upper part at $x=0$ and at 9.5 Å to isolate
each top opening. Refine the lower part at 4.8 Å and the uncertain
strip at 6.083 and 6.084 Å, splitting the new upper slice by arm.
Recover every coarse volume, free hull area and curved expanded-atom
wall contribution, including every atom separately. Compare both
partitions to the whole. Require overlapping bounds of width at most
$10^{-12}$ in nm³ or nm² for these integrals. Keep this numerical
width separate from uncertainty about the physical split.

The cuts and route are supplied. This study tests their interpretation,
with no change to automatic feature classification.
