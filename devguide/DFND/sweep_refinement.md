# How much of the dry mesh can one probe reach?

**15 December 2026 · [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180).**
A probe in a sealed void reaches three dry tetrahedra in the control
below. Only two have a shore. Summing a volume for each shore would
miss one contribution here and count another twice in the asymmetric
control. We therefore integrate once on each dry tetrahedron, using
all admissible positions of the selected component as sources.

## A body can reach past an edge

Use the following centers in nm, with $h=15/16$ and $p=1/2$.

| Atom | Center | Radius |
| --- | --- | --- |
| 0, 1 | $(-h,0,0),(h,0,0)$ | 3/8 |
| 2, 3 | $(0,1,0),(0,0,1)$ | 3/8 |
| 4, 5 | $(0,-1,0),(0,0,-1)$ | 5/8 |

The independent hull checker and strict graph find one finite component
with no opening. Local checks keep all six obstacles in the physical
model. Only 0123 can host a center. Tetrahedra 0125 and 0134 share faces
with 0123. The remaining tetrahedron 0145 shares only edge 01.

The point $x=(0,1/8,1/8)$ is strictly admissible in 0123. Scale 0145
about the origin by $1/3$. The origin lies on edge 01, so the smaller
tetrahedron stays inside 0145. Its farthest vertices have squared
distance $130/576 < p^2$ from $x$. Convexity gives an independent lower
bound of $(2h/6)/27=5/432$ nm³ on the covered volume of 0145.
The refined integration bounds it between 0.060634 and 0.078564 nm³.

This verifies a contribution from a cell with no wet face neighbor.
It creates no center passage, shore or external access. Nor does it
make shared edges a necessary condition. The source search uses distance
and region ownership, without any incidence requirement.

## Two independent refinements

The [previous study](swept_union.md#partition-the-target-once) bisects
the target triangles or tetrahedra. Finer targets resolve the boundary
of a union of probe balls. Two other errors can remain. A finite set of
poses can miss reachable points, and an outer convex hull can bridge
a curved excluded region between poses.

[Source refinement](../../devtools/benchlab/swept_union.py) bisects the
widest coordinate span of each candidate outer enclosure. Clip the
original power cell by both closed halfspaces and repeat the chord
bracketing on each piece. Keep the label of the original wet region.
For a new strictly free vertex $x$ in the cell of atom $i$, choose an
original vertex $v$ maximizing $(x-a_i)\cdot v$. Then

$$
\|x+t(v-x)-a_i\|^2-\|x-a_i\|^2
=2t(x-a_i)\cdot(v-x)+t^2\|v-x\|^2\geq 0
\qquad (0\le t\le 1).
$$

The segment stays in the power cell, so the label at $v$ applies at $x$.
The same argument inside a child gives a free child vertex for any
admissible point there. A child with no free vertex of the requested
region can be skipped. The [barrier control](../../tests/test_sweep_refinement.py)
checks two disconnected regions of one power cell after clipping.

Keep the parent proofs. For an undecided target simplex, any one
admissible pose covering every vertex proves coverage. Exclusion through
children requires exclusion by every surviving child. A depth limit
leaves each undecided piece in the upper bound only. The two source
halves can describe overlapping sweeps. Only target pieces contribute
additive measure.

### Known area and volume

In $[0,2]^3$ place an atom of radius 1 at the origin and take $p=1/2$.
Within the box, a point is swept exactly when its norm exceeds 1.
For a norm between 1 and $3/2$ inclusive of the upper end, move the
center radially just beyond $3/2$. A larger norm admits the point itself.
The triangle inequality excludes the closed unit ball.

Use the square at $z=0$ and the octant tetrahedron $x+y+z\le 2$.
The removed quarter disk and eighth ball fit completely. The exact
measures are $4-\pi/4$ nm² and $4/3-\pi/6$ nm³. Hold the target depths
at 9 for area and 12 for volume.

| Source depth | Area interval (nm²) | Volume interval (nm³) |
| ---: | ---: | ---: |
| 0 | [2.156250, 3.875000] | [0.469401, 1.318034] |
| 3 | [2.773437, 3.457032] | [0.666666, 1.102540] |
| 6 | [3.128906, 3.343750] | [0.684895, 0.961264] |

All intervals here and below are rounded outward for display. Tests
enclose the analytic values using directed bounds for $\pi$. Compare
the full interval width with a nonnegative absolute tolerance in the
same units, before display rounding. At depth 6 both widths meet 0.4
in their respective units. Both requests at 0.01 remain `unresolved`.
These tolerances exercise the checker and set no scientific defaults.

### Cost on the surface groove

Use [the frozen groove replay](swept_union.md#controls-and-replay)
at 2.2 Å, interface 3. Change `source_depth` on `_targets` and the two
depths on `_measures`. Four incident and 94 remote enclosures survive the
initial box filter. These widths describe the union on one polygon and
its dry neighbor. They are approximate, in nm² and nm³ respectively.

| Source depth | Target depths, area / volume | Area width | Volume width | Integration (s) |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 12 / 15 | 0.0040540 | 0.0015062 | 5.3 |
| 2 | 12 / 15 | 0.0027026 | 0.0013208 | 17.3 |
| 0 | 14 / 17 | 0.0026285 | 0.0010297 | 11.7 |
| 2 | 14 / 17 | 0.0014090 | 0.0008576 | 33.8 |

For timing within each pair, prepare the depth-2 trees once and use just
the roots for depth 0. Preparation took about 31 s per pair. Peak process
RSS stayed below 320 MiB on one CPU on Ixtlilton. On this interface
refining only the target gave tighter bounds at lower cost than refining
only the source. Combining the refinements gave the tightest bounds.
The measurements do not establish an optimal allocation across cases.

## Sum over dry cells

For one declared finite parent $C$ and the full-dimensional dry mesh $D$,
the [component integrator](../../devtools/benchlab/swept_component.py)
bounds the [past-beach measure](strict_contact_contract.md#body-reach-and-contact)

$$
V_D(C)=\sum_{T\in D}\operatorname{vol}
\left(T\cap\bigcup_{x\in C} B^\circ(x,p)\right).
$$

1. Match the atoms, radii, probe and mesh to the `positive_area` receipt.
   Use the checked hull of those atoms. Check each flat declaration
   with the exact determinant. Flat rows have zero volume.
2. Certify pairwise disjoint interiors of all full cells. After the box
   test look for separated projections onto face normals or cross
   products of edges. Equality permits boundary contact. Reject a pair
   without a separating plane. All vertices belong to the hull and the
   sum of exact volumes must equal its volume.
3. Check each dry cell independently for absence of center regions and
   match the complete support to the recorded banks. Check wet partitions,
   anchors and [component joins](component_shore_reach.md). Retain the
   declared finite membership. The integrator does not search for
   missing global ports.
4. On each dry cell, use the union of all source regions of $C$. Skip a
   source only with a certified gap of at least $p$ between bounding
   boxes or a subsequent exclusion proof. Add the disjoint target
   intervals and test the **total** width. Empty dry support gives
   exactly zero. Keep different parents separate even if their values
   coincide. Their body sweeps can overlap.

### Small hulls at a width of 0.1 nm³

The [controls](../../tests/test_swept_component.py) use one level of
source refinement for these replays. A common absolute width illustrates
the stopping rule. In particular, it gives limited relative precision
on small volumes.

| Control | Dry cells | Target depth | Volume interval (nm³) | Status |
| --- | ---: | ---: | ---: | --- |
| Edge-only contribution | 3 | 15 | [0.328369, 0.430985] | unresolved |
| Same input | 3 | 16 | [0.339202, 0.420170] | met |
| Asymmetric, two shores on one dry cell | 1 | 15 | [0.208882, 0.275452] | met |
| Split carriers, each of two parents separately | 2 | 15 | [0.069534, 0.129296] | met |

The depth-15 group took 22 s in one process and the depth-16 repeat
19 s in another, including input and hull checks. Peak RSS stayed below
170 MiB on one CPU. The automated controls use smaller budgets.

```python
from fractions import Fraction as F
from devtools.benchlab.swept_component import _component_volume
from tests.test_swept_component import _asymmetric, _ring, _split

for example, depth in ((_ring, 15), (_ring, 16), (_asymmetric, 15), (_split, 15)):
    model, data = example()
    for parent in data.raw['region_graph']['components']:
        result = _component_volume(
            model, data, parent['id'], source_depth=1,
            volume_depth=depth, max_width_nm3=F(1, 10),
        )
        print(example.__name__, depth, parent['id'], result['status'],
              result['bounds'], result['by_dry_cell_nm3'])
```

The total depends on which carriers are wholly dry. The [diagonal
control](strict_contact_contract.md) changes that set while keeping
the physical obstacles fixed. The [contact study](limiting_contacts.md)
tests limiting atom contacts separately. The [dry volume pilot](sweep_precision.md)
tightens the boundary contributions on this control and measures two
passage cells with matched exclusions. The [complete dry sweep](passage_sweep.md)
meets the chosen total budgets on the groove and tube. A transferable
precision target and catalogue promotion remain open.

## Verification scope

The replay above reproduced all five intervals in 38.1 s with 173136 KiB
peak RSS. The 71 focused tests cover the two refinements, dry accounting,
local and component reach, contact controls and reporting. Ruff, focused
mypy, report indexes and offline comparative checks passed. These are
developer checks on the Python route. The native engine, public defaults
and feature registration are unchanged. The full suite, installed builds
and remote CI remain for a validation checkpoint.
