# Correcting probe connectivity in DFND tetrahedra

**Research checkpoint, 2026-12-02.** In the six-carbon system, a 1.4 Å probe
can cross from tetrahedron A into B and from B into C. Both crossings exist,
yet a probe entering B from A cannot reach C while it stays inside B. The default local-capacity query
represents B with one graph node and admits the walk A–B–C. The geometric
reference finds two disconnected sets of admissible probe centers inside B.
The strict shared-face query gives each set its own node and connects it to
its neighbors through the part of the shared face it can actually reach.
[Six-carbon BenchLab study](../../../docs/content/benchlab/synthetic/separated_gates/index.md)

The source now implements `DFNDQuery(connectivity_policy='shared_faces')` through
the public Topography result. The [qualification record](validation.md#native-query-receiving)
covers the region graph, its cost and temporal identities. The [pilot catalog
and replay](pilot.md) preserves the earlier experiments. Reference
work belongs to [Forgejo #41](https://git.uibcdf.org/MolI/topomt/issues/41).
The existing [Forgejo #136](https://git.uibcdf.org/MolI/topomt/issues/136)
tracks physical qualification of native candidates on the tubes.

## What has to be connected?

For a probe of radius $p$ and an atom of center $c_i$ and radius $r_i$, the
closed ball of radius $r_i+p$ excludes the probe center. Inside the **closed**
tetrahedron $T$ the free set is

$$F_p(T)=\{x\in T:\ \|x-c_i\|>r_i+p\ \text{for every atom }i\}.$$

The probe center can cross an artificial mesh face or edge. Atomic tangency
blocks it under this reference convention. Each connected component of
$F_p(T)$ is a local region. A face can have several connected free patches,
an edge several free intervals, and an interior region can have no exit.
Residence answers whether $F_p(T)$ is nonempty. Through-passage asks which
face patches belong to the same local region. Connectivity within the finite
atomic-center hull and paths that leave the hull for exterior solvent are
separate queries.

## Where the six-carbon walk breaks

Use the PDB serials. A is (1,2,3,4), B is (1,2,3,5), C is (1,2,5,6)
and D is (1,2,4,6). In B, let $M$ be the midpoint of edge 3–5. Any route
from the side of atom 3 to the side of atom 5 crosses the triangle formed
by 1, 2 and $M$. In this central section, the carbon centers 1 and 2 are
4 Å apart and $M$ is 2 Å above the line between them. For carbon radius
1.70 Å the upper position of a probe center touching both has height
$h(p)=\sqrt{(1.70+p)^2-2^2}$ in Å.

| Probe | Height at simultaneous contact | Inside B |
| --- | ---: | --- |
| 1.0 Å | 1.814 Å | The gap above the contact admits a bent path between the two gates. |
| 1.4 Å | 2.369 Å | Atoms 1 and 2 cover the entire triangle. Free positions survive on both sides. |

The ideal passage closes at $p=\sqrt{8}-1.70\simeq1.128427$ Å. At both
tested probes the same five edges and all four faces admit strictly free points
and B is resident. At 1.4 Å the two free intervals on 3–5 lie in distinct
regions. The face-to-region map gives the actual exits.

| Region of B at 1.4 Å | Internal face containing edge 1–2 | Other exits |
| --- | --- | --- |
| Side of atom 3 | 1–2–3 leads to A | One patch on 1–3–5 and one on 2–3–5 |
| Side of atom 5 | 1–2–5 leads to C | The other patch on each of 1–3–5 and 2–3–5 |

Within the hull at 1.4 Å, A and one side of B and D belong to one region.
C and the other side of B and D belong to the second. Both regions reach
exterior solvent. Repeating the unit in the 16-carbon system preserves two
end-to-end paths. DFND reports one wet group for each system. The finite
hull is essential when asking whether the probe can change paths internally.
[16-carbon BenchLab study](../../../docs/content/benchlab/synthetic/parallel_passages/index.md)

![Central sections of B and of the 16-carbon tetrahedron with a single-atom barrier](sections.png)

Both panels show $x=0$, with coordinates in Å. On the left, $M$ lies between
the contact heights. On the right, atom 1 covers the triangle reaching two
different edges of tetrahedron (1,3,5,10).

## Geometric rules worth keeping

1. **Two atoms can cover a cut.** Choose one of the six vertex pairs and a
   point on the opposite edge. If the two expanded balls cover the full
   triangle from their centers to that point, and there is a strict free
   witness on each side, those witnesses are disconnected in $T$. The pilot
   tests the opposite midpoint and a point of simultaneous coverage on the
   opposite edge when one exists. B has three opposite-edge pairings,
   1–2 with 3–5, 1–3 with 2–5, and 1–5 with 2–3. Each edge in a pairing
   can supply the two atoms. In asymmetric `offset_B` the midpoint
   stays free and the cut is at two fifths of the edge. Each atom uses its
   own radius.
2. **One atom can cover a different cut.** Choose a vertex and two edges
   meeting at a corner of its opposite face. If its expanded ball reaches
   an interior point of each edge, convexity covers the triangle from the
   vertex to those two points. In (1,3,5,10) of the 16-carbon system, atom 1
   reaches both 3–5 and 3–10. At 1.4 Å their midpoints are $\sqrt{8}$ Å
   and 2 Å from atom 1, respectively, within its 3.10 Å exclusion radius.
   The pair rule misses this split.
3. **Count occupied sides of cuts.** Record on which side of every covered
   plane each strictly free witness lies. Distinct combinations certify
   distinct regions. The number of observed combinations is a **lower
   bound**. Equality with an independently established complete count
   assigns one region to each occupied combination. A free point proves
   residence. Failure to find one leaves residence unresolved.

These rules give five detections among ten split tetrahedra in the mixed-radius
holdout. An exact count is already available in BenchLab for the unresolved
cases. At a fixed probe the four vertex atoms define a point $q$ of equal
power $W$, using $\pi_i(x)=\|x-c_i\|^2-(r_i+p)^2$. A power bound can prove
emptiness whenever $\operatorname{dist}(q,T)^2\ge W$, including $W\le0$.
For the remaining cases, check that every atom capable of intersecting $T$ has
$\pi_i(q)\ge W$. Under that condition, $q$ inside $T$ certifies a single
connected region. With $q$ outside, free points project onto the visible
faces and connectivity can be counted there. When an additional atom
invalidates the condition, BenchLab uses the checked three-dimensional
construction.
[Derivation and assumptions](../../../docs/content/benchlab/synthetic/isolated_tetrahedron_connectivity.md)
· [BenchLab implementation](../../../devtools/benchlab/tetrahedron_connectivity.py)

## Native shared-face graph

Keep the existing triangulation. For each system, frame, radius assignment
and probe, compute the free patches
of each shared face once. Give each local region the patches it reaches.
Neighboring tetrahedra then acquire an edge only through the **same free
patch**. Keep the source tetrahedron and atom serials on every local node,
including resident regions with no face patch. Boundary patches identify
which regions touch the finite hull. Check each atom that can obstruct the
support, including atoms outside the four vertices.

The pilot stores reference regions, edge intervals and face-patch incidence.
The strict query enters through `DelaunayFlowNetwork.get_topography`.
`ProbeAtlas` resolves each local partition, and `build_region_graph` assembles
the finite graph. For source-level tracing, compare the result against the
independent verifier and then follow the same component key through the
registry and public features.
[Geometric kernel](../../../topomt/dfnd/core/probe_regions.py)
· [Shared-face assembly](../../../topomt/dfnd/region_graph.py)
· [Component registry](../../../topomt/dfnd/components.py)
· [Public conversion](../../../topomt/dfnd/api.py)
· [Qualification and replay](validation.md#native-query-receiving)
