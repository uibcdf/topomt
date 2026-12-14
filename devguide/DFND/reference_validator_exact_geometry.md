# Exact geometry in the reference reader

**14 December 2026 · [Forgejo #41](https://git.uibcdf.org/MolI/topomt/issues/41).**
This is the follow-up to the [review](reference_validator_review_2026_12_14.md).
The changes live in the developer reference and its BenchLab consumers.
Strict DFND, its dry graph, public feature registration and the volume
precision requests retain their previous definitions.

## The triangular case

The reader still checks all encoded source identities, full dimension,
canonical primitive supporting planes, three noncollinear witnesses for
each plane, positive normal equilibrium and rank. Compute the sign of
each plane at **every** source position using integers and positive
common denominators. A plane containing exactly three distinct positions
of a full-dimensional source hull cuts out their triangle. Its vertices
and three edges are exact. Recover those incidences from the checked
equalities, independently of the producer's triangulation.

Suppose every proposed facet passes this test. Each edge of a
three-dimensional convex polytope belongs to exactly two facets. Count
unordered pairs of vertex IDs and require every count to equal two.
Distinct canonical supporting planes rule out duplicate facets. If a
true facet were missing, a path in the connected facet adjacency graph
from a supplied facet to the missing one would cross an edge of count
one. Thus the supplied nonempty family is complete. Its vertices are
exactly the union of its triangle vertices. Compare their canonical
source list with the certificate and reconstruct the ordered facets,
dimension and positive rational volume as usual. An open edge fails
verification.

Repeated source positions or a plane with extra coplanar centers use the
original all-triples proof within its existing limits. Clipping still
enumerates all feasible triples of the clipped halfspaces. The ordinary
limit stays at 192 planes. An explicit
`HullLimits(max_triangular_facets=244)` permits the island's larger
unclipped triangular hull. A proof cannot grant itself that allowance.
External reading must opt in afresh. The numeric model, serialized proof
and digest are independent of the local budget. The reviewer can identify
the incidence route by `rational-triangular-incidence/1` on a source hull.

## Independent segment and face checks

The power-cell reader expands each atom's affine form once per local
inventory and reduces differences to primitive integral planes. It still
tests every original inequality and compares the owner's quadratic
power with all other expanded spheres. Once a segment's endpoints lie
in the verified convex polytope, the entire segment lies in the domain.
The reader tests the distance minimum against every ball, with early
exit on a collision. It deliberately retains an independent all-atom
calculation alongside DFND's local owner predicate.

Write the two endpoints as integer triples divided by $a$ and $b$,
and the center and expanded radius of one ball with common denominator
$c$. Let $D$ be the edge displacement scaled by $ab$, $W$ the displacement
from the start to the center scaled by $abc$ and $S$ the radius scaled
by $abc$. Define $P=W\cdot W-S^2$, $L=D\cdot D$ and $U=W\cdot D$.
Require $P>0$. When $U\le0$ the start is closest, including zero length.
When $U\ge cL$ and $U>0$, require $P+c(cL-2U)>0$. In the interior require
$PL>U^2$. Equality is always blocked. The producer and arbitrary
point-to-point queries keep the rational projection and domain checks.

The [differential tests](../../tests/test_reference_validator_integer_edges.py)
exercise both directions of all 720 candidate edge occurrences from the
30 rational controls, including the 242 blocked occurrences. Other
controls cover a later blocking atom, extreme rational denominators,
endpoint contact, zero length and malformed cells.

## Lifetime of verified data

The local hull constructor passes its untrusted proposal directly to
the checked domain. A standalone hull certificate still undergoes a
complete check. No serialized object or new reader inherits acceptance
from a previous call.

For the analytic integral the reader returns checked vertices and
support planes to the immediately following face reconstruction. A
cell without a free vertex is covered by its owner's convex ball.
Keep every such cell in topology, skip its zero integral and release
local geometry after building the signed pieces. The pieces can be
used at increasing precision within that calculation. A fresh read
verifies again. The adaptive eight-region control needs one plane
construction through 512 bits, down from five. A corrupted second
input still fails.

Hash the ordered work record one encoded triangle at a time, preserving
the same canonical bytes. A legacy saved scientific certificate can be
checked again. Progress files bind the exact checker source, so old
in-flight work requires its original kernel. The
[reuse tests](../../tests/test_reference_validator_geometry_reuse.py)
exercise both the empty and nonempty byte streams, sensitivity to order
and agreement with the rational producer's planes.

## Measurement and next decision

The [serial readings and reproduction protocol](../evidence/reference_validator_geometry_2026_12_14/README.md)
include one matched pair on the deeper well. Elapsed time to check
that saved certificate fell from 46.32 s to 26.99 s. Integration and
final reduction still took 19.33 s. Its peak process memory changed
little. Sample new inputs and repeat the measurements before projecting
either result to other models.

For [S1, S3 and S5](reference_validator_performance_plan.md#implementation-sequence),
separate the remaining interval arithmetic from progress serialization
and reduction. Compare one, two and four workers under a bounded allocation,
including startup, interrupted work and aggregate memory. Revisit Rust
after identifying the expensive operations and retaining a separate
reference implementation. Keep serial execution as the default. The
current bounds on atoms, vertices and signed pieces still apply.
