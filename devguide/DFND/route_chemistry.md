# Which atoms limit this route?

26 December 2026 · [#151](https://git.uibcdf.org/MolI/topomt/issues/151)
and [#37](https://git.uibcdf.org/MolI/topomt/issues/37) · BenchLab and public reader
on the static [delivery route](../topography_implementation_route.md#delivery-evidence-and-transition-to-proteins).

Closing a side passage can change the atoms facing a traveller without
changing the radius profile on the main axis. A second route on the
same channel can encounter a different part of its wall. To recover
both effects, keep the supplied objective and endpoints, the direction
of travel, the local limiting atoms and the coverage of their labels.
For the current public decision, see [Reading a traversal](#reading-a-traversal).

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
the returned incidences. Every selected atom competes, even when only a
few atoms have labels. For unequal radii, repeat this sweep within
each radius class and [compare their surfaces](#unequal-atom-radii).

* A **span** gives the contributors on an open interval and the
  arclength of its closest approach on the closure. A **station** gives the
  position, arclength, clearance, contributors and label coverage at
  a switch, vertex or minimum. Adjacent legs share their common
  station. A later visit to the same position counts separately.
  All distances are in nm. Rational and quadratic arithmetic locates
  switches. Square roots use outward bounds on the DFND 192-bit grid.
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

## Unequal atom radii

In the [two-chamber tube](../../docs/content/benchlab/synthetic/two_chamber_tube/input_v1.json)
the two outer rings have radius 0.25 nm per atom and the middle one
0.3125 nm. Use the probe at 0.215 nm and follow the axis from
$x=-0.5$ to $x=0.5$ nm. The central ring limits **64.7524%** of that
length. Choosing nearest atom centers would give 50%. The actual
minimum clearance is about 0.217830 nm at the middle ring. The
four simultaneous limiting atoms there have indices 4 through 7.

| Control | First switch (nm from start) | Second switch | Central length (nm) | Minimum at (nm from start) |
| --- | ---: | ---: | ---: | ---: |
| Original | 0.176238 | 0.823762 | 0.647524 | 0.5 |
| Middle displaced by 1/32 nm | 0.195454 | 0.843516 | 0.648062 | 0.53125 |
| Added buried atoms | 0.176238 | 0.823762 | 0.647524 | 0.5 |

**Independent prediction.** Consider corresponding atoms in adjacent
rings and their distances to a point on the axis. Equal clearance
places the point on the branch of a hyperbola closer to the smaller
atom. Its foci are the two centers. Let $c$ be half their separation
and $a=1/32$ nm half the difference in radii. The squared transverse
distance to the line of centers is $h^2=9/32$ nm². The displacement
from the perpendicular bisector obeys

$$
w^2 = a^2 \left(1+\frac{h^2}{c^2-a^2}\right).
$$

In the symmetric control $w^2=39/7168$ nm². The middle ring gains
$w$ at each end. The shifted control uses two different values of $c$.
All three cases check both transitions and the public limiting station.

**Algorithm.** The [envelope sweep](../../topomt/dfnd/_route_envelope.py)
partitions each leg at the switches within each radius class. Each
remaining open interval has one winning distance law per class, possibly
shared by several atoms. For a pair with $\delta=R_i-R_j>0$ use

$$
A(t)=D_i(t)-D_j(t)-\delta^2,\qquad
Q(t)=A(t)^2-4\delta^2D_j(t).
$$

$A$ is affine. A negative $A$ gives smaller clearance for atom $i$.
Otherwise the sign of $Q$ orders the two clearances. Retain roots of
the quadratic or linear equation only on the correct branch. This
excludes spurious roots from squaring. Keep coincident curves and
point tangencies. Order the canonical real quadratic roots with
disjoint rational bounds. The private sweep signals an inseparable
pair with an `ArithmeticError` subclass. The public reader preserves
clearance and reports the profile as unresolved. Evaluate the owners at every cut by exact
signs and once between consecutive cuts, where no pair can change
order. Merge adjacent pieces with identical owner sets.

Each station has `position_bounds_nm`. `position_nm` is available for
rational positions. A global minimum must minimize some individual
atom's distance on a whole leg, so it occurs at a rational projection
or endpoint. Compare the corresponding radicals before rounding.
Use outward bounds for span lengths and their weighted sums.

The pair checks cover two switches, tangent contact, permanent ties
and deliberately unresolved ordering. A three-radius control adds
95 direct checks. A seeded panel of 32 sets of 15 spheres adds 308
interior comparisons against direct 256-bit distance intervals and
reverses each traversal. These point checks supplement the analytic
cases. The original sweep compared all pairs of active radius classes
per interval. The [cost experiment](#cost-of-several-radius-classes)
tests a smaller set. Protein throughput and refinement of overlapping
root intervals remain open.

### Disjoint limiting atoms and local wall atoms

**Keep both atom lists.** In the original tube, look between
0.1796875 and 0.18359375 nm from either end. The largest sphere
centered on the axis there is limited by atoms 4–7. For a probe of
radius 0.215 nm the connected wall inside the same slice belongs
entirely to atoms 0–3 at the left end and 8–11 at the right end.

The two transitions can be predicted separately. Let $s$ measure
distance from the nearer end, $d=0.5$ nm the ring separation and
$\rho_o,\rho_m$ the outer and middle atom radii enlarged by the
probe. The switch on the axis occurs at $s=d/2-w$, about 0.176238 nm.
For the fixed-probe wall, each pair of expanded spheres gives concentric
disks on a transverse plane. The larger disk hides the smaller one.
Their squared radii coincide at

$$
\rho_o^2-s^2=\rho_m^2-(d-s)^2,\qquad
s=\frac{d^2+\rho_o^2-\rho_m^2}{2d}\simeq 0.187969\ \mathrm{nm}.
$$

The chosen slices lie strictly between these events. The
[test](../../devtools/tests/test_route_chemistry.py) checks the
inequalities using the received probe radius, then requests both
connected walls from `get_feature_route_access`. Both have four
positive-area contributors, all outside the four atoms that limit
axial clearance. A wall label describes the environment exposed to a
probe of the chosen size. A route label identifies the atom restricting
local expansion at a specific center.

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

## A mixed residue on an authored channel

The [leucine control](../../devtools/tests/test_residue_route.py) at
`bc8bc6f0` uses four copies of the RDKit sequence Gly–Leu–Gly.
MolSysMT supplies the graph, atom names and molecule membership.
The fixture restores the groups explicitly from RDKit monomer records.
All four leucines have residue ID 2. Their group indices 1, 4, 7 and 10
keep the copies separate. Only their eight selected carbons have
authored coordinates. Use the same square and probe as in the propanol
control, with the selection requested in reverse. All 68 heavy atoms
enter the reference-state recognition. This is a chemical mapping
test on a synthetic channel. It supplies no peptide conformation.

| Support | Original contributor indices | MolSysMT hydrophobic site matches | Matched share |
| --- | --- | --- | ---: |
| Left open half | 8, 25, 42, 56 | 8, 25, 42 | 75% of length |
| Right open half | 5, 22, 39, 59 | 59 | 25% of length |
| Whole wall | All eight wall contributors | 8, 25, 42, 59 | 50% by count, wall area and contact area |

The full graph assigns the matches to Cβ. The Cα sites remain
unmatched. Every contributing group has the same Grantham scale value
of 4.9, so a residue score alone cannot distinguish the two halves.
The [mapped scale](feature_wall_areas.md#ordered-group-annotations)
remains a BenchLab experiment.

* Clearing the name of group 4 leaves atoms 22 and 25 without a group
  assignment. The other three groups retain 75% coverage. A changed
  group map fails verification.
* In a separate atom assignment, omit 8 and give 22 an explicit `None`.
  Coverage is 75% again, with a different missing set. Each class can
  represent 3/8 to 5/8 of the full traversal. The unknown length is
  5/128 nm, or 39.0625 pm. Historical wall areas scale by $10^6$
  from nm² to pm².
* Reload the public profile under pm defaults with fresh recognition
  disabled. The historical and source-verified assignments agree.
  Moving atom 8 by 0.05 nm fails the current-source check.

## Cost of several radius classes

For more than three active radii on an open rational interval, take one
winner at its midpoint. Check every other class against that fixed
winner. A strict loser with no valid equality on the interval loses
throughout by continuity. Retain midpoint ties, coincident laws, point
tangencies and any class that crosses the winner. Check both endpoints
against all applicable classes, including those active at one point only.

For $k$ classes and $s$ survivors including the reference, the number
of pair equations is $k-1+(s-1)(s-2)/2$. The baseline is $k(k-1)/2$.
The [24-class control](../../devtools/tests/test_route_chemistry.py)
keeps a point tie with 23 pair equations instead of 276. In the worst
case all classes survive. Ranking up to two events per pair against
the surviving classes can still take cubic work on one interval.

Single idle-priority CPU on Ixtlilton, `MolI_dev@3.14`. Compare
`bc8bc6f0` and `38ae5740` before moving the sweep into the package.
Each row starts with `random.Random(151)`. Generate 96 spheres in
order $i=0,\ldots,95$. Draw integer coordinates with `randint` on
[-64,64], [16,96] and [-24,24] and divide each by 16. Set the radius
to $(8+i\bmod k)/128$ nm. Use exact fractions for the segment
$(-4,0,0)$ to $(4,0,0)$ nm and for the spheres. Prepare `_segment_sites`
once per row. Measure `list(_envelope(*inputs))` with `process_time`
in three pairs, alternating the first implementation from the baseline.
Require identical ordered event keys and atom IDs in every run.

| Radii | Output records | Baseline median CPU ms | Screened median CPU ms |
| ---: | ---: | ---: | ---: |
| 1 | 6 | 1.450 | 1.588 |
| 2 | 11 | 5.528 | 5.492 |
| 4 | 11 | 22.500 | 14.168 |
| 8 | 11 | 107.561 | 30.900 |
| 16 | 11 | 572.385 | 75.647 |
| 32 | 9 | 2910.301 | 155.430 |

Only the last four rows use the screen. These timings exclude mesh
construction, route validation, station reporting and chemistry. They
describe a single synthetic segment.

## Reading a traversal

At `c0faadc9` the [public reader](../../docs/content/user/reading_topography.md#which-atoms-limit-the-journey)
and BenchLab share the same surface calculation. Independent checks
come from the authored geometry and direct distance comparisons above.
Use `get_feature_route_clearance` for a capacity alone. Request
`get_feature_route_profile` for the ordered contributors on a supplied
path. Record `objective` even when paths share endpoints. Keep the
registered strict parent and existing feature classification.

The [detached profile](../../tests/test_route_profile.py) preserves
the original clearance, including the mesh, probe and vertex sequence.
On the two-chamber axis the outward and return legs visit the limiting
position at 0.5 and 1.5 nm. Reloading and assigning labels do not repeat
the envelope calculation. Reuse `composition` with original source IDs,
or `hydrophobic_composition` when the initial capture included sites.
A route may have a measured clearance but no separable sequence of
events. Preserve `status='unresolved'`, `reason='inseparable_events'`
and no lengths. An unavailable route, an unresolved profile and a
measured route with no labels remain distinguishable.

```bash
python -B -m pytest --receptor=llm tests/test_route_profile.py \
  devtools/tests/test_residue_route.py devtools/tests/test_route_chemistry.py
```
