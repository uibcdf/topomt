# How far can one component reach across a shore?

**15 December 2026 · [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The [local study](shore_reach_bounds.md) asks which incident regions can
place the probe across a wet–dry polygon. Here we keep the polygon and
probe fixed and allow the center to move anywhere in the same finite
component. A center in another tetrahedron can cover a polygon missed
by every incident center. It can also cover a patch that an incident
center already covers.

## Two scopes for one polygon

Fix a query, a shore $P$, its wet neighbor $T$, dry neighbor $D$ and
an incident component $C$. Let $L$ collect all regions of $C$ in $T$
and $M$ all its regions in other wet cells. We use the closed carriers
with strict all-atom clearance. A center on a shared boundary may belong
to both sets. The reported positive witnesses lie in the interiors of
their distinct source cells. For $p>0$ let

$$
B(P,A)=\operatorname{relint}(P)\cap\bigcup_{x\in A} B^\circ(x,p).
$$

Then $B(P,C)=B(P,L)\cup B(P,M)$. The same union applies to the swept
body inside $D$. Empty $B(P,L)$ rules out a local beach. It leaves
$B(P,M)$ open. Keep the term **beach** scoped to its incident region
in the [contact contract](strict_contact_contract.md#body-reach-and-contact).
Record component coverage separately. A remote placement adds no edge to
the DFN and supplies no passage for the center through $P$.

The [developer replay](../../devtools/benchlab/component_shore_reach.py)
uses one row per `(dry_interface_id, component_id)`. A parent with two
incident regions contributes once. A second parent in the same source
cells gets its own row. Remote means a different carrier, even one hop
away. Components without any region in $T$ and paths via OCEAN are
outside this question.

## An example with an independent answer

Use the following six sites in nm with $p=1/2$. The last column gives
the radius excluded to the center.

| Site | Coordinates | Atomic radius | Expanded radius |
| --- | --- | ---: | ---: |
| 0 | $(-1,0,0)$ | $1/4$ | $3/4$ |
| 1 | $(0,2,0)$ | $1/4$ | $3/4$ |
| 2 | $(1,0,0)$ | $1/4$ | $3/4$ |
| 3 | $(0,-1,0)$ | $3/8$ | $7/8$ |
| 4 | $(0,0,2)$ | $13/8$ | $17/8$ |
| 5 | $(0,0,-2)$ | $1/4$ | $3/4$ |

The upper shore 024 lies in $y=0$ between 0124 and 0234. Every free
center in the upper half has

$$
x^2+y^2+(2-z)^2>(17/8)^2.
$$

**Local gap.** For $0\le z\le2$, $|y|\le0.51$ and $|x|\le1$, this
requires $z<0.2$ and $|x|>0.5$. The nearer of sites 0 and 2 would be
at squared distance below $0.5^2+0.51^2+0.2^2<(3/4)^2$, a contradiction.
Every admissible center in 0124 therefore has $y>0.51>p$. The remaining
part of 0234 has $y<-0.51$, hence $|x|<0.49$ and $x^2+y^2\le1$.
The same top-site bound forces $z<0.2$ there. Site 3 blocks it because
$2(0.49)^2+0.2^2<(7/8)^2$. Thus 0234 is dry.

**Remote reach.** Join $(0,1,1/16)$ through $(0,1,0)$ to
$X=(0,1/8,-1/4)$ in 0125. Both segments clear all six expanded balls.
For example, squared distance to site 4 on the second segment is
$5-3t/4+53t^2/64$ for $0\le t\le1$. Its minimum exceeds $(17/8)^2$.
The sphere centered at $X$ covers $Q=(0,0,1/8)$ in the interior of the
triangle and $Y=(0,-1/16,1/8)$ inside 0234. Their squared distances are
$10/64$ and $45/256$, both below $p^2$. The independent whole-hull
validator finds one connected region and one hull opening.

**Same centers, smaller body.** Set $p=1/16$ and add $7/16$ to every
atomic radius. All expanded balls stay fixed. Within $0.07$ of the
triangle, $|y|\le0.07$ and $z\ge-0.07$. The top-site bound now implies
$z<0.2$ and $x^2>(17/8)^2-2.07^2-0.07^2>0.47^2$. A base endpoint blocks
every such position since $0.53^2+0.07^2+0.2^2<(3/4)^2$. Even the whole
component misses $P$. This control changes the atoms as well as the
probe. It does not test radius nesting for fixed atoms.

The [regressions](../../tests/test_component_shore_reach.py) also shorten
both coordinates along diagonal 02 of the earlier square bipyramid to
$\pm63/64$ to fix the diagonal. Two components occupy the same two wet
cells. Each must retain its own two regions. A sealed five-atom example
has no other carrier. Its remote result is absent.

## How each decision is checked

1. Match the positive-area query to the received atom model. Reconstruct
   the power partition of each listed wet cell and locate every anchor.
   Require a bijection with the independent local components. Check each
   two-sided patch and seam witness against both local partitions. Rebuild
   connectivity from these verified joins and compare the exact member sets
   with the supplied finite parents. A blocked witness, broken connection,
   duplicate parent ID or missing owner invalidates the replay.
2. Validate the actual polygon and dry neighbor and reuse the
   [local exclusion proof](shore_reach_bounds.md#how-to-prove-exclusion).
   For a remote region start with both signs of the face normal. The
   source tetrahedron may lie on either side of the plane. Sort carriers
   by the squared distance between their axis-aligned box and the polygon
   box. When this lower bound reaches $[p(1+2^{-16})]^2$, every remaining
   carrier has a certified gap.
3. If the nearest polygon point $q$ is outside the source cell, choose
   a source vertex $v$ minimizing $(x-q)\cdot v$ for a trial vertex $x$.
   This minimizes the first derivative of squared distance to $q$ along
   the feasible segments to the vertices. Perturb toward $v$ and the
   source barycenter. Check the full center segment and strict coverage
   of points inside the polygon and dry cell. A failed trial gives no
   negative evidence by itself.
4. Accept a single placement from any member as proof of reach. A gap
   requires a bound on every member, including any skipped by the box
   bound. Preserve threshold, exclusion and unresolved states as in
   the local study. The remote search can stop at the first success.
   Its witness identifies a source region. It does not enumerate all
   contributing regions.
5. For two successes, consider the segment between their two polygon
   points. For centers $a,b$ the difference
   $\|q-a\|^2-\|q-b\|^2$ varies affinely on the segment. Try the zero
   crossing or an endpoint covered by both. Check strict coverage by
   both spheres at that point and at an inward displacement toward the
   dry barycenter. Continuity gives common positive area and volume.
   Failure leaves overlap open. Other placements or other polygon
   points can still give overlap.

A negative bound covers the declared member regions. The replay checks
each of their joins and partitions but does not search for missing
tetrahedra, polygons or unreported paths in the full hull. The independent
whole-hull counts in the controls have their own evidence.

## Results on the frozen passages

Use the [same four inputs and exact received radii](shore_reach_bounds.md#frozen-passage-replay).
Each query has one parent. Counts refer to positive-area polygons, including
the actual subdivisions. Each of the first four count columns describes a
disjoint outcome. The overlap count is a lower bound within the **Both**
column. All failures of reach here have a proved gap.

| Case | Probe (Å) | Local only | Remote only | Both | Neither | Reached / total | Proved overlap |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Groove | 1.4 | 1 | 8 | 13 | 52 | 22 / 74 | 10 |
| Groove | 2.2 | 1 | 2 | 27 | 16 | 30 / 46 | 24 |
| Tube | 1.4 | 0 | 6 | 46 | 24 | 52 / 76 | 41 |
| Tube | 1.2 | 0 | 6 | 41 | 36 | 47 / 83 | 32 |

All 129 local positives persist. Other cells contribute 22 additional
polygons. Of the 127 polygons reached from both sets, 107 have a strict
overlap witness from the first pair. The [subsequent sweep study](swept_union.md)
found strict witnesses for the other 20 as well. These first counts
measure neither coverage fractions nor volume. Counts across radii refer
to different sets of polygons.

The following pairs give `(dry_interface_id, remote region_id)` for every
remote-only success in this Python replay. Interpret IDs only within the
specified query. A second valid witness could have another ID.

| Query | Pairs |
| --- | --- |
| Groove 1.4 Å | (3, 6), (5, 5), (13, 20), (29, 38), (31, 38), (34, 42), (35, 42), (37, 44) |
| Groove 2.2 Å | (22, 28), (34, 27) |
| Tube 1.4 Å | (9, 9), (12, 12), (19, 18), (26, 9), (32, 37), (50, 10) |
| Tube 1.2 Å | (27, 12), (29, 5), (33, 51), (37, 33), (51, 24), (54, 14) |

### Replay

Run one query at a time from the checkout. The four passes used one CPU
and peaked below 320 MiB RSS per process. Elapsed times including input
reconstruction and witness checks were about 138, 71, 157 and 213 seconds
in table order. These are observations for the reference study.

```python
from collections import Counter

from devtools.benchlab.component_shore_reach import _component_reach
from devtools.benchlab.passage_banks import GROOVE, TUBE, _receive
from topomt.dfnd.data import DFNDData

case, radius = GROOVE, 1.4
model, data, _, _ = _receive(case, radius, 'python')
query = data.dfn.query.replace(dry_adjacency='positive_area')
result = data.network.get_topography(query=query, backend='python', workers=1)
study = DFNDData(data.network, result)
rows = list(_component_reach(model, study))
print(Counter((r['local']['status'], r['remote']['status']) for r in rows))
print(Counter(r['status'] for r in rows))
print(sum(r['overlap'] is not None for r in rows))
print([(r['dry_interface_id'], r['remote']['region_id']) for r in rows
       if r['local']['status'] == 'gap' and r['status'] == 'reached'])
```

The [union study](swept_union.md) partitions a polygon and a dry
tetrahedron into disjoint pieces. A placement covering
every vertex of a convex piece certifies its full coverage. A bound
excluding all centers within $p$ of the piece excludes its contribution.
Keep all undecided pieces in the upper bound. Check subdivision, shared
boundaries and known overlaps before interpreting any area or volume.
Maintain separate evidence for limiting contacts with atomic surfaces.

Local verification for #180 included the four serial replays, a repeat
of the guide example on the 2.2 Å groove, 53 focused tests of contact,
reach and reporting, Ruff, focused mypy and offline guide checks. The
full suite and remote CI remain for the next validation checkpoint.
The study leaves the public API and catalogue unchanged. No installed
build or additional backend is qualified by this evidence.
