# Measuring a probe sweep without double counting

**15 December 2026 · [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The [component study](component_shore_reach.md) found 127 shores reached
both locally and from another tetrahedron of the same component. Its first
pair of poses proved overlap on 107. Searching more positions now proves
common positive area and volume on **all 127** in the four frozen queries.

## Which union?

Fix one finite parent and one interface. Keep the [same local and remote
center sets](component_shore_reach.md#two-scopes-for-one-polygon) $L$ and
$M$. For a support $K$ and a center set $A$, write

$$
W_K(A)=K\cap\bigcup_{x\in A}B^\circ(x,p).
$$

We measure area on the actual common polygon $P$ in nm² and volume in its
entire dry neighbor $D$ in nm³. Bound $W_K(L)$, $W_K(M)$, their union
and their intersection. A center can cover part of $D$ through another
face. The volume belongs to the chosen component and dry cell.
**Never add this volume per shore.** When several shores touch one dry
cell the local and remote split can change while the union stays fixed.
Different parents can also have overlapping sweeps.

## Results on frozen inputs

[Input digests and receiver](../../devtools/benchlab/passage_banks.py)
· [implementation](../../devtools/benchlab/swept_union.py)
· [controls](../../tests/test_swept_union.py).

| Query | Shores | Reached by both sets | First overlap proof | Wider search |
| --- | ---: | ---: | ---: | ---: |
| Groove 1.4 Å | 74 | 13 | 10 | 13 |
| Groove 2.2 Å | 46 | 27 | 24 | 27 |
| Tube 1.4 Å | 76 | 46 | 41 | 46 |
| Tube 1.2 Å | 83 | 41 | 32 | 41 |

The wider search found two placements in different wet tetrahedra. Both
strictly cover one relative-interior point of $P$ and one interior point
of $D$. The proof uses continuity and holds even for very small patches.
All 20 formerly open cases now have witnesses. This observation is specific
to the four queries. Two disjoint patches can occupy the same polygon.

### Two measured interfaces and their dry neighbors

These intervals are rounded outwards for display. The depths are longest-edge
bisections of each starting triangle and of the dry tetrahedron. One depth
increment halves the measure of a child relative to its parent.

| Query and interface | Support | Depth | Whole support, approximately | Union bounds | Overlap bounds |
| --- | --- | ---: | ---: | --- | --- |
| Groove 2.2 Å, 3 | Polygon (nm²) | 12 | 0.135 | [0.079497, 0.083552] | [0.068950, 0.071456] |
| Same | Polygon (nm²) | 14 | 0.135 | [0.080189, 0.082818] | [0.069724, 0.070953] |
| Same | Dry cell (nm³) | 15 | 0.0135 | [0.007032, 0.008539] | [0.005570, 0.006774] |
| Same | Dry cell (nm³) | 17 | 0.0135 | [0.007266, 0.008296] | [0.005803, 0.006564] |
| Tube 1.4 Å, 1 | Polygon (nm²) | 12 | 0.099706 | [0.021907, 0.024781] | [0.021907, 0.024781] |
| Same | Dry cell (nm³) | 15 | 0.000320847 | [0.00004372, 0.00005482] | [0.00004372, 0.00005447] |

In the groove at depth 14, local coverage exceeds 0.06972 nm² and remote
coverage exceeds 0.08018 nm². Their sum already exceeds the entire
0.135 nm² triangle. The union is below 0.08282 nm². In volume, the width
of the union interval falls from 11.16% to 7.63% of the dry cell after
two more levels. Matching display bounds do not prove equality of sets.
The other polygons have reach or overlap decisions only.

## Why the bounds enclose a continuous sweep

### Bound the possible centers

Check the [component membership and geometric joins](component_shore_reach.md#how-each-decision-is-checked)
and the [local power partitions](shore_reach_bounds.md#how-to-prove-exclusion).
In a convex power cell $V$ of atom $i$, a center is free exactly when
$\pi_i(x)=\|x-a_i\|^2-(R_i+p)^2>0$. Keep the free vertices belonging to
the requested local region. From each such vertex $x$, consider the
chord to every other vertex $y$. For $d=y-x$,

$$
\pi_i(x+td)=c-2bt+at^2,\quad
c=\pi_i(x),\quad b=(a_i-x)\cdot d,\quad a=d\cdot d.
$$

If the chord meets the closed obstacle, bracket its **first** contact
on the decreasing part up to $\min(1,b/a)$. A tangency splits the
strict interval. Forty exact binary steps keep a free endpoint and
a blocked endpoint. The original free vertices and free endpoints are
valid probe positions. The convex hull $E$ of the original selected
vertices and blocked endpoints encloses the entire selected free set
of $V$. Blocked endpoints supply only the outer bound.

To see why, suppose a selected free center were outside $E$. A closed
halfspace containing it can strictly separate it from $E$. Intersect
$V$ with this halfspace. The [radial vertex argument](shore_reach_bounds.md#how-to-prove-exclusion)
gives a free vertex of the clipped polytope in the same region. Each
such vertex is an original vertex or a cut on an original edge. In the
second case, move along that edge toward the endpoint of nondecreasing
power. The endpoint is free in the same region. The cut lies either
between two connected free endpoints or on the segment from a free
endpoint to its first blocked bracket. Both cases put it in $E$,
contradicting separation. Taking all chords includes every edge.

### Partition the target once

Triangulate the ordered convex polygon as a fan. Each triangle's
fraction of the area is rational, obtained by projecting its oriented
area vector onto the total. Enclose the total area with a directed square
root at 96 binary places. The tetrahedral volume is rational. Bisect the
longest edge of a target simplex. Siblings have equal measure and disjoint
interiors. Bound each group independently on each simplex.

* **Covered.** One admissible pose covers every vertex strictly. Convexity
  puts the whole simplex inside its ball. Different poses covering different
  vertices would be insufficient.
* **Excluded.** Every relevant outer hull is at least $p$ away. For a trial
  direction $n$, compute the minimum projection of the source vertices
  minus the maximum projection of the target vertices. A positive difference
  at least $p\|n\|$ proves separation by Cauchy–Schwarz. Search for up to
  eight directions by moving toward the nearest point of a support segment.
  Failure to separate preserves the candidate.
* **Unknown.** Refine or keep the full piece in the upper bound. An empty
  group contributes zero. Inherited decisions continue to hold on children.

Use a common integer scale divisible by every target coordinate denominator
and the probe denominator, with enough bits for all midpoints. Flooring a
source point moves it by less than two scaled units in Euclidean norm.
The same bound applies to corresponding convex combinations. Contract
the witness radius and expand the exclusion radius by two scaled units.
The physical model stays fixed. Include a leaf once for the union when
either group covers it, and once for overlap when both do. Upper bounds
use possible coverage with the same Boolean operations.

Refining the target alone can leave a residual interval. A finite set of
poses can miss coverage and convex hulls can fill in curved gaps. Refine
source cells as well before committing to a requested precision. An
exhausted budget cannot establish absence or a point estimate.

## Controls and replay

Two unit spheres with centers one unit apart share a lens of volume
$5\pi/12$ and have union volume $9\pi/4$. In their central plane the
lens area is $2\pi/3-\sqrt{3}/2$. A unit sphere moving along $[-1,1]$
on the first axis sweeps a capsule of volume $10\pi/3$ and central area
$\pi+4$. The sweeps on the two halves share the unit ball at zero.
Both controls check the analytic measures against the computed intervals.
Other tests cover repeated poses, subdivision, tangency, distinct parents
on the same carriers and the asymmetric six-atom control.

Use the checkout on a single CPU. For the tube choose `TUBE, 1.4, 1`
and depth 12. The assertion about the sum tests double counting.

```python
from devtools.benchlab.passage_banks import GROOVE, TUBE, _receive
from devtools.benchlab.swept_union import _measures, _targets
from topomt.dfnd.data import DFNDData

case, radius, face_id = GROOVE, 2.2, 3
model, data, _, _ = _receive(case, radius, 'python')
query = data.dfn.query.replace(dry_adjacency='positive_area')
result = data.network.get_topography(query=query, backend='python', workers=1)
study = DFNDData(data.network, result)
(target,) = _targets(model, study, interface_id=face_id)
for d in (12, 14):
    measures = _measures(target, model.probe, area_depth=d, volume_depth=d+3)
    for label, row in measures.items():
        print(d, label, row['leaves'])
        for key in ('local', 'remote', 'union', 'overlap'):
            interval = row[key]
            print(key, float(interval.lower), float(interval.upper))
        assert row['local'].lower + row['remote'].lower > row['union'].upper
```

To replay the overlap column, use the same `model` and `study` for each
of the four queries. The generator verifies wet cells once per query.
The sweep of the 279 polygons took about 59, 62, 212 and 111 seconds in
table order on Ixtlilton with one CPU and below 330 MiB peak RSS per
process. The two selected queries included additional measurements.
The first three passes projected all remote candidates before testing
a local pose. The last pass evaluated them lazily in the same order.

```python
from devtools.benchlab.swept_union import _shared

confirmed = {}
for target in _targets(model, study):
    witness = _shared(model, target)
    if witness is not None:
        key = target['interface_id'], target['component_id']
        confirmed[key] = witness
print(len(confirmed))
```

The search tests inner poses near the polygon, using their projected
points to seek a shared patch. It moves both centers into their respective
source interiors and checks each complete segment against the original
atoms. It also moves the shared point inside the polygon and verifies
strict coverage of that point and the point inside the dry tetrahedron.
A failed search alone would leave the overlap question open.

The result remains a developer study. Before reporting component totals,
require independent precision targets, refinement of the center enclosure
and disjoint support accounting across dry cells. Preserve the separate
question of limiting atom contacts. No catalogue change follows from
the presence of overlap alone.

Local verification under #180 covered 61 focused tests of the sweep,
component reach, local bounds, contact and reporting, the four Python
replays and the refined groove example. Ruff, focused mypy and the
offline guide checks passed. Run the full suite and applicable CI at
the next validation checkpoint. The public API, other backends and
installed builds remain outside this study.
