# Which atoms limit this route?

26 December 2026 · [#151](https://git.uibcdf.org/MolI/topomt/issues/151)
and [#37](https://git.uibcdf.org/MolI/topomt/issues/37) · BenchLab experiment
on the static [delivery route](../topography_implementation_route.md#delivery-evidence-and-transition-to-proteins).

Closing a side passage can change the atoms facing a traveller without
changing the radius profile on the main axis. A second route on the
same channel can encounter a different part of its wall. To recover
both effects, keep the supplied objective and endpoints, the direction
of travel, the local limiting atoms and the coverage of their labels.

## Matched controls

Use the [frozen input](../../docs/content/benchlab/synthetic/channel_with_blind_side_arm/input_v1.json)
and its [independent reference](../../devtools/benchlab/side_arm_reference.py).
The common lattice spacing is 0.25 nm, the atom radius 0.125 nm and the
probe radius 0.09375 nm. Atom 97 closes the right gate in the blind arm.
Vacancies keep their places in the original index space.

1. Take the shortest Euclidean passage from west to east. The straight
   segment is free in both states, attaining the lower bound given by
   the distance between its endpoints.
2. From west, enter the left gate and follow the prescribed bends to
   the distal landmark. This approach ends inside the channel.
3. Follow the same bends and return through the right gate to east.
   This is a prescribed detour. A collision anywhere disqualifies the
   whole traversal, even with free vertices and two valid end openings.

The [tests](../../devtools/tests/test_route_chemistry.py) check each
segment against the reference validator's sphere test. For the local
oracle, each vacant site has occupied neighbors one step above and below.
At a site, list every occupied axial neighbor. Halfway to the next site,
the nearest atoms lie at squared distance `5/4` in lattice units. Within
either open half of that edge only transverse neighbors of the nearer
site can win. The midpoint of the half edge has squared distance
`17/16`. Enumerate these exact shells directly from the source coordinates.
This checks the complete owner sets, including ties, independently of
the envelope computation.

## Continuous profile

The [developer reader](../../devtools/benchlab/route_chemistry.py)
validates the source namespace against the [selected input](../topography_input_context.md#molecular-atom-order).
It uses `Topography.get_feature_route_clearance` on the supplied
polyline, retaining the original route, end openings, probe, feature,
frame, mesh, result and attribution. Only a measured traversal receives a
profile. Forward collinear subdivisions can then be removed. Bends,
reversals and repeated visits keep their traversal order.

For a segment from $a$ to $b$ set $v=b-a$, $L^2=v\cdot v$ and
$d_i=(c_i-a)\cdot v/L^2$ for atom center $c_i$. Its squared distance is

$$
D_i(t)=L^2t^2-2L^2d_it+\lVert c_i-a\rVert^2,\qquad 0\le t\le 1 .
$$

With a common radius $R$, the atoms minimizing $\sqrt{D_i(t)}-R$
also minimize $D_i(t)$. Removing the common quadratic term leaves
lines. Sort by decreasing slope, group coincident lowest lines and
sweep their intersections with a stack. Retain zero-width ties.
The cost per segment for $n$ atoms is $O(n\log n)$ comparisons plus
the returned incidences. The full source competes, even when only a
few atoms have labels. Unequal radii require a different comparison.

* A **span** gives the contributors on an open interval and the
  arclength of its closest approach. A **station** gives the exact
  position, arclength, clearance, contributors and label coverage at
  a switch, vertex or minimum. Adjacent legs share their common
  station. A later visit to the same position counts separately.
  All distances are in nm. Rational arithmetic locates switches and
  minima. Square roots use outward bounds on the DFND 192-bit grid.
* The **clearance** is the limiting radius at the position. A smaller
  probe there can still have a gap. A **wall atom** has a measured
  positive-area contribution to the [fixed-probe wall](feature_wall_areas.md).
  Keep these two assignments separate.
* For a descriptive length fraction, split each open span equally
  among its tying atoms. A point alone has zero length. Missing labels
  retain their shares. Coverage divides annotated length by total
  traversal length. Keep local coverage even at a point of zero weight.
  This convention has no residence-time or interaction-energy meaning.

## What changes when the right gate closes?

Withhold atom 95's label. Mark the side-arm atom 80, the central
pillar atom 76 and the remaining atoms separately. The test uses
authored markers to isolate geometry. Each accepted route has a
minimum clearance of 0.125 nm. Minima below include terminal positions.

| State | Route | Length (nm) | Minima | Atoms with positive length | Label coverage |
| --- | --- | ---: | ---: | ---: | ---: |
| Blind | Direct | 1.5 | 7 | 27 | 23/24 |
| Returning | Direct | 1.5 | 7 | 26 | 17/18 |
| Blind | Distal | 1.5 | 7 | 25 | 1 |
| Returning | Distal | 1.5 | 7 | 24 | 1 |
| Blind | Detour | Blocked | — | — | — |
| Returning | Detour | 2.5 | 11 | 38 | 23/24 |

At 1 nm along the direct route the blind control has contributors
91, 93, 95 and 97. Opening the gate removes 97. Over the surrounding
0.25 nm, coverage falls from 3/4 to 2/3. The total wall changes
from 40 to 41 atoms. Atom 80 belongs to both walls and never limits
the direct route. It receives 1/16 nm on the distal approach. Atom
121 joins the tie precisely at the tip of that approach, adding zero
length. Atom 76 receives 1/16 nm on the direct route and 3/16 nm
on the returning detour.

Adding vertices at 1/8, 1/2 and 3/4 of each leg reproduced the complete
profile exactly. The original public candidate sets match all the exact
minima on these fixtures. A reversal preserves the per-atom lengths,
and retracing the approach doubles the traversed length.

Reproduce in `MolI_dev@3.14` with one worker, SciPy/Qhull and Python DFND.

```bash
python -B -m pytest --receptor=llm devtools/tests/test_route_chemistry.py
```

## Different atoms of the same group

Can a wall look identical overall while presenting different chemistry
at each entrance? The [molecular control](../../devtools/tests/test_route_sites.py)
places four propan-1-ol groups around a synthetic channel. The two internal
carbons of each group are at $x=\pm 5/64$ nm, at one corner of the square
$y,z=\pm 1/4$ nm. Their radii are 0.17 nm. Only these eight atoms enter
the mesh, selected in reverse index order. All 16 heavy atoms remain in
the chemical graph. The probe radius is 0.14 nm.

MolSysMT `942c8483cfcd`, runtime `0.23.0+1045.gbe9aadc06`, receives the
complete RDKit graph. Its reference-state `smarts_hydrophobic_atoms`
assignment matches the internal carbon farther from oxygen. The other
carbon remains unmatched by this rule. The groups have identical names
and separate indices. Changed ends of a group change the chemistry while
leaving the eight sites used for the geometry fixed.

| Groups with oxygen at the left | Matched share of whole wall | Left half | Right half |
| --- | ---: | ---: | ---: |
| None | 50% | 100% | 0% |
| Group index 2 | 50% | 75% | 25% |
| All four | 50% | 0% | 100% |

On the axial segment from left to right each carbon pair exchanges
ownership at $x=0$. The four carbons on the left have original indices
1, 5, 9 and 13. The four on the right have indices 2, 6, 10 and 14.
All eight contribute at the midpoint. Each open half gives the four
local atoms equal weight. As a separate check, clip the channel using
`get_feature_route_access(include_boundary=True)` at the same midplane.
Every point on one side is closer to the carbon on that side of its
pair. Symmetry gives the four wall patches on each side equal areas.
Both the center wall and the atomic contact areas reproduce the table.
This equality of length and area fractions depends on the symmetry.

`hydrophobic_route` rechecks the current full source and obtains the
captured assignment through `hydrophobic_composition`. It retains the
wall with its complete recognition record alongside the route result.
It reads the selected source axis from the assignment so that a site
can take part even if it has no positive wall area. Reuse with a changed
reference graph fails. A valid recheck does not run recognition again.
The three controls gave one mesh key, one result key and three chemical
graph keys. These are synthetic presentations of chemically different
parts of one group. Protein residues, other states and binding energetics
remain outside the evidence.

```bash
python -B -m pytest --receptor=llm devtools/tests/test_route_sites.py tests/test_wall_chemistry.py
```
