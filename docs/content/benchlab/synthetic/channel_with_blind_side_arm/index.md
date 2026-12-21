# A channel with a blind side arm

A probe can enter this side arm from either end of the main channel. To
leave the arm it must cross the same interior window again. What evidence
in the DFN distinguishes this geometry from a corridor that rejoins the
channel farther along? Try opening one site in the
[companion case](../channel_with_rejoining_side_arm/index.md), or compare
both geometries in the [worked notebook](side_arms.ipynb).
{download}`Download the Jupyter notebook <side_arms.ipynb>`.

## Where can the probe go?

Two exterior mouths lie at opposite ends of an east–west passage. A side
arm leaves the passage through the left gate, bends right and ends above
the closed right gate. We chose a point near its end before computing the
DFN. All four inputs use a 7 × 7 × 3 lattice with spacing 2.5 Å, atoms of
radius 1.25 Å, and a spherical probe of radius 0.9375 Å. Paths stay inside
the atomic-center hull. The gate windows are **interior sections**.

| Open gates | What the independent validator finds | Public features at the same probe radius |
| --- | --- | --- |
| Left | The distal point can reach both mouths. Cutting out the left junction box separates the west arm, east arm and blind arm. | One `Channel` with two child `Mouth` features. |
| Neither | The distal point still fits the probe, but its whole region is enclosed. West and east remain connected. | The same two-ended family and one `Void`. |

The independent checker uses all expanded atoms to test the whole hull.
It also checks the complete transverse plane through the gates. Each
occupied site covers its square tile. At a vacant gate the closest
obstacle in an in-plane direction $u$ has squared distance
$L^2+\rho^2-2L\rho m$, where $L$ is the spacing, $\rho$ the distance from
the gate center and $m=\max(|u_x|,|u_z|)$. Within the tile,
$\rho\le L/(2m)\le Lm$, so the distance decreases outwards. The strictly
free part of that tile forms a single window around its center. Adjacent
layers lie at least one spacing away. Of the 21 tiles, only the left gate
has such a window in the blind geometry. Closing it covers the whole
plane. [Frozen protocol](protocol.md) · {download}`Atomic input for all four states <input_v1.json>`
· {download}`Independent all-atom reference <reference_v1.json>`
· {download}`Reference with the left gate blocked <left_blocked_reference_v1.json>`.

## What can the graph distinguish?

Of the channel's 55 wet DFN regions, 35 lie on at least one mouth-to-mouth
route that never repeats a region. The other 20 form one connected group
attached to that through passage at region 42. All four regions containing
the distal witness lie in this group. We computed the routes on the original
DFN, including seams, before locating the witness. Region 42 also contains
the independently fixed center of the left junction. Its free witness is
1.25 Å from that center along the side arm. This locates the attachment on
the thin control. The full spatial extent of the junction remains open.

The two atomic gates remain useful even though only two hull mouths exist.
A walk from either entrance has just one possible remote mouth, so counting
competing exits cannot locate this three-arm junction. On the measured
input, public `Topography` exposes the channel and both mouths. Its motif
list contains no side-arm or junction assignment. Python and Rust give the
same regions, contacts, named paths and public families.
{download}`DFND profiles for both states and backends (JSON.gz) <blind_dfnd_v1.json.gz>`.

To reproduce the independent reference and one DFND profile from the checkout:

```bash
python -m devtools.benchlab.side_arm_reference blind reference.json
python -m devtools.benchlab.side_arm_study blind dfnd.json --backend python
```

## Raising a cut from the deepest region to the mouths

Suspend the DFN from its exterior mouths. Give each region a height of
$-d$, where $d$ counts the fewest internal hops to any mouth. A blade
moving upwards admits the deepest regions first. At depth 15 the blind
arm first appears as three connected regions. All three contain the
distal probe point. At 14 its fourth incident region joins them. Another
local maximum appears at 12 and the two groups meet at 11. At 7 their
group contains exactly the 20 side regions that lie outside every simple
mouth-to-mouth route on this graph. Raise the blade to 6 and regions 42
and 9 enter together. Region 42 touches the side group, region 9 touches
the main passage, and face patch 28 connects the pair. Opening only the
opposite window gives a 21-region side group at 6. In that case a single
new region, 16, joins it to the passage at 5.

```{figure} bottom_up.png
:alt: Bottom-up depth trees and counts, with mouths at the top. The example peaks at 14 and 12 meet at 8. In the blind arm a 20-region group at 7 joins the main passage at 6.

Read upwards from the deepest dots. On the left, each dot is one
connected maximum plateau. On the right, each column is an original
region. A band's width counts the regions present at that cut.
```

The same dendrogram can hang like a root system in three dimensions.
The trunk at depth zero contains the whole connected channel. Its tips
are locally deepest groups. Two horizontal coordinates spread the
descendants around the trunk. Only height measures depth in the DFN.

```{figure} bottom_up_roots.png
:width: 470px
:alt: Three-dimensional tree of the blind side arm, with two deep orange tips below the blade at seven hops and two shallower tips on the main passage.

At depth 7 the blade intersects the orange branch while it is still
separate from the main passage. Raise the blade to 6 in the notebook
to see the two groups join. The small numbers identify peak plateaus.
```

The return passage also has four maximum plateaus and the bent through
channel has three. A depth maximum identifies a deep part at this graph
resolution. To establish a blind end, check where the arm can reconnect
and what happens when its interior window closes. The
[bottom-up notebook](bottom_up.ipynb) lets you select a component and
raise the blade one hop at a time.
{download}`Download the notebook <bottom_up.ipynb>` ·
{download}`Download the trees, crossings and source-indexed supports <bottom_up_v1.json.gz>`.

The [parent depth query](../../../user/reading_topography.md#find-depth-cores-and-saddles)
reports two tied passes at depth seven, where the two depth-eight
cores merge. Each pass has its own set of face or seam crossings
into both deeper groups. The blind group meets the through passage
at the separate join at depth six.

The [wide-window control](../channel_with_wide_blind_side_arm/index.md)
removes one adjacent atom. It retains a physical blind arm while allowing
simple through routes to visit all four regions containing the distal point.
The [volume comparison](../channel_with_wide_blind_side_arm/index.md#how-far-does-the-arm-extend)
also distinguishes the 18 regions above the narrow left window (depth 8)
from the 20 outside every simple through route (depth 7).

The [blocked main passage](../channel_with_rejoining_side_arm/index.md#can-the-side-arm-bypass-a-blockage)
tests all four gate arrangements. The blind arm remains reachable
from one end but cannot carry the probe to the other.
The [inferred-root study](inferred_roots.md) locates the single
attachment and measures the side-arm volume from the strict channel.

```{toctree}
:hidden:

protocol
side_arms
bottom_up
inferred_roots
inferred_roots_protocol
```
