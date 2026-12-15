# Can the probe reach this shore from this region?

**15 December 2026.** Developer study for [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180).
The [strict contact contract](strict_contact_contract.md#body-reach-and-contact)
distinguishes a mesh contact, a path for a center and a swept body. A dry
tetrahedron accepts no center. A sphere centered next door can still reach
through their common polygon. This study decides whether that happens
**anywhere** on the polygon from one specified local region.

## What the decision covers

Let $T$ be a wet tetrahedron, $D$ a dry neighbor, $P$ their shared
closed convex polygon or a specified subpolygon of positive area, and
$C$ one connected region of strictly free centers in $T$. At fixed
probe radius $p>0$ in nm, define

$$
d(C,P)=\inf_{x\in C,\ q\in P}\|x-q\|.
$$

A beach of positive area exists exactly when $d<p$. Strict coverage of
even a boundary point extends into the relative interior of $P$ and
across it into the interior of $D$ by continuity. The [study code](../../devtools/benchlab/shore_bounds.py)
retains one result per `(dry_interface_id, region_id)` within a query.

| Result | Evidence |
| --- | --- |
| `reached` | An interior free center, a relative-interior beach point and an interior past-beach point. Both points lie strictly inside the probe. |
| `gap` | A lower bound $d\ge p(1+2^{-16})>p$. This fixed margin is a sufficient test. |
| `threshold` | Exclusion at $p$ and a blocked limiting center at distance $p$ approached from $C$. Hence $d=p$. |
| `excluded` | $d\ge p$. Equality and a smaller positive gap remain possible. |
| `unresolved` | No witness and incomplete exclusion within the cut budget. |

Apply these statements locally. A remote center in the same component
might cover the same polygon. A sealed component can admit placements.
Reach alone gives neither the covered fraction nor a dry volume, an atom
contact, external access or lateral confinement. The result has no effect
on `Topography` registration.

## How to prove exclusion

1. Recover the actual polygon, including partial overlap across different
   triangulations. Check convex order, containment, positive area and the
   opposite sides. Start with every selected atom in each tetrahedron.
   Define $\pi_i(x)=\|x-a_i\|^2-(R_i+p)^2$. Discard a site only when a
   retained site has strictly smaller power at all four vertices. The
   difference is affine, so that ordering holds everywhere in the cell.
2. Reconstruct each local partition with the [power-cell validator](../../devtools/reference_validator/verify/power_cells.py).
   Check the certificate and require zero free components in $D$.
   Locate all incident DFND anchors in the independent partition of $T$.
   Require exactly one per checked region. Invalid geometry, inconsistent
   owners or validator resource limits abort the calculation.
3. In a power cell of site $i$, $\pi_i$ is the minimum power. Intersect the
   cell with an outer approximation to the closed distance-$s$ neighborhood
   of $P$, starting at $s=p$. Every retained halfspace contains that entire
   neighborhood by Cauchy–Schwarz,

   $$
   n\cdot x\le\max_{q\in P}n\cdot q+s\,\overline{\|n\|}.
   $$

   Start with the face normal pointing into $T$. Use rational arithmetic
   and round the norm upward on a $2^{-80}$ grid. Enumerate vertices of
   the clipped polytope by exact plane intersections.
4. Every free point $x$ in this polytope connects to a free vertex in its
   own region. Choose a vertex $v$ maximizing $(x-a_i)\cdot v$. Since $x$
   is feasible, $(x-a_i)\cdot(v-x)\ge0$. Along the segment for $0\le t\le1$,

   $$
   \pi_i(x+t(v-x))=\pi_i(x)+2t(x-a_i)\cdot(v-x)+t^2\|v-x\|^2.
   $$

   The minimum power stays positive. Use the same argument in the
   original cell to assign each free clipped vertex to a checked region.
   This also justifies skipping original cells with no free vertex of
   that region. Absence of such vertices in every clipped cell proves
   exclusion. A zero-power vertex can supply the limiting center if a
   free vertex of the requested region gives the same nonnegative dot
   product. Then every $t>0$ on the approach is free.
5. For each candidate free vertex, project onto the polygon, clamping to
   its edges when necessary. Move the center toward that point with weight
   $2^{-k}$, then move the center and the two test points into the wet
   cell, polygon and dry cell with barycentric weights $2^{-2k}$ for
   $k=8,16,32,64,128$. Check the whole center segment against every
   original atom and both strict distance inequalities. This can recover
   a pose even when outward rounding put the vertex slightly too far away.
6. If candidates remain, add a support plane in the direction from the
   nearest polygon point to the farthest candidate. Scale its largest
   absolute coordinate to $2^{32}$ and round the components to integers.
   Recompute the support for that direction. Any direction is safe for
   exclusion. Repetition or budget exhaustion leaves the cell unresolved.
   Use eight extra planes by default, with a study limit of sixteen.
7. After exclusion, try the same directions at $s=p(1+2^{-16})$ to
   certify a gap. Only the search neighborhood expands. All atom powers
   and region assignments still use the original probe. One placement
   settles reach. Otherwise require exclusion in every relevant cell
   before using a limiting witness, and the wider bound in every such
   cell before reporting a gap.

## Two controls with known answers

The [five-atom construction](dry_contacts_and_probe_reach.md#five-atoms-give-a-threshold-we-can-solve)
uses units of $1/16$ nm. It gives $d^2-p^2=5(p-15/4)$ for the original
radii. At $15/4$ the test recovers the limiting center on the axis.
At $15/4-2^{-30}$ it finds a placement. At $15/4+2^{-30}$ it proves
exclusion while the analytic gap is smaller than the wider test.
The [tests](../../tests/test_shore_bounds.py) also exercise two sealed
controls with identical center geometry and opposite body reach, and
the [lower tip that limits penetration](strict_contact_contract.md#which-atoms-line-the-component).

For the [square bipyramid](strict_contact_contract.md#what-survives-retriangulation)
with diagonal 02 above and below, take wet cell 0124, dry cell 0234
and $p=5/8$ nm. Split face 024 at the median from tip 4 to the origin.
Its halves have $x=y\ge0$ and $x=y\le0$. Each of the two local free
regions reaches the whole face somewhere. Each reaches only one of
the two halves. A hand check in nm follows.

* A free center in the upper cell satisfies
  $x^2+y^2+(2-z)^2>(17/8)^2$ because of tip 4. Thus
  $x^2+y^2>33/64$. Also $x^2+y^2\le2$ and $0\le z\le2$ imply $z<1/2$.
* On the separating plane $x+y=0$, cell 0124 has $x=-y\ge0$.
  Freedom would require $x>1/2$. Its squared distance to corner
  $(1,-1,0)$ would then be $2(1-x)^2+z^2<3/4<(7/8)^2$.
  This is impossible. The anchors $(1,0,0)$ and $(0,-1,0)$ stay on
  opposite sides. The checked local count is two.
* For $x+y>0$ the squared distance to any point $(u,u,w)$ with $u\le0$
  is at least $x^2+y^2>33/64>p^2$. Reflection in $x+y=0$ gives the
  other exclusion. The [explicit positive placement](../../tests/test_dfnd_contact_controls.py)
  and its reflection verify the near halves. With only the initial
  normal both far halves stay unresolved. Refinement proves both gaps.

## Frozen passage replay

Use the [pinned input digests and receiver](../../devtools/benchlab/passage_banks.py)
for `surface_groove` (240 atoms) and `straight_tube_narrow_dense` (81).
Use the Python strict graph and `dry_adjacency='positive_area'`. The
local validator receives the binary coordinates and radii exactly in
nm. The graph supplies candidate cells, polygons and labels. The
validator reconstructs the center regions for those cells independently.
This check cannot discover a missing polygon elsewhere in the mesh.

| System | Probe (Å) | Shores | Region pairs | Earlier positive pairs | Reached pairs | Pairs with gap | Reached shores |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Groove | 1.4 | 74 | 75 | 9 | 15 | 60 | 14 |
| Groove | 2.2 | 46 | 46 | 21 | 28 | 18 | 28 |
| Tube | 1.4 | 76 | 76 | 38 | 46 | 30 | 46 |
| Tube | 1.2 | 83 | 83 | 23 | 41 | 42 | 41 |

All 91 earlier positive pairs have strict witnesses again. The 189
previously unresolved pairs divide into 39 additional positives and
150 gaps. At 1.4 Å the groove has one polygon reached from two
different regions. All 22 groove pairs on partial overlapping triangles
at that radius have a gap. At 2.2 Å all 12 such pairs have reach.
Changing the probe changes the wet and dry cells and the list of shores.
Comparing these counts cannot establish a change in swept area.

In the groove at 1.4 Å, interface 17 and region 33 illustrate why we
try an inward step even from outside the distance bound. The squared
distance of the outer vertex exceeds $p^2$ by about
$1.7\times10^{-58}$ nm². Rounding it onto the boundary would lose the
strict test. The checked segment gives an actual placement.

### Reproduce one query at a time

Run from the checkout in the development environment. The four full
reference passes took roughly 30–126 seconds each on one CPU in this
study, excluding input reconstruction. Peak process RSS stayed below
330 MiB. The first tube run at 1.4 Å preceded within-query partition
reuse. The example below also reproduced the same counts for that
tube in 80 seconds including reconstruction with reuse. These are
resource observations for the validator. They give no estimate of DFND
query speed.

```python
from collections import Counter

from devtools.benchlab.passage_banks import GROOVE, TUBE, _receive
from devtools.benchlab.shore_bounds import _bounded_reach
from devtools.benchlab.shore_reach import _local_reach
from topomt.dfnd.data import DFNDData

case, radius = GROOVE, 1.4
model, data, _, _ = _receive(case, radius, 'python')
query = data.dfn.query.replace(dry_adjacency='positive_area')
raw = data.network.get_topography(query=query, backend='python', workers=1)
study = DFNDData(data.network, raw)
trial = _local_reach(model, study)
rows = list(_bounded_reach(model, study))
for a, b in zip(trial, rows, strict=True):
    assert a['dry_interface_id'] == b['dry_interface_id']
    assert a['region_id'] == b['region_id']
    if a['status'] == 'reached':
        assert b['status'] == 'reached'
print(Counter(r['status'] for r in rows))
print(len({r['dry_interface_id'] for r in rows}))
print(len({r['dry_interface_id'] for r in rows if r['status'] == 'reached'}))
```

The [passage regression](../../tests/test_dfnd_contact_review.py) includes
the near-boundary example and a tube placement. Keep the full replay
separate from routine unit tests. The [component replay](component_shore_reach.md)
extends the search to other carriers in the same component and tests
overlapping contributions. Preserve separate evidence for
limiting atom contacts before using any of these observations for
confinement.

Local verification under #180 covered the four Python replays, the
shore, contact, reporting and comparative-finding tests (48 passed),
Ruff, focused mypy and the offline guide checks. The next scheduled
validation checkpoint should run the full suite and applicable CI
against the candidate revision. Installed builds, the wider synthetic
catalogue and other backends remain outside this developer study.
