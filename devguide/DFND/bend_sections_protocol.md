# Does a change of tangent change access on the 120° bend?

**Pre-run protocol for [#180](https://git.uibcdf.org/MolI/topomt/issues/180),
16 December 2026.** Extend the [U experiment](u_sections.md) to the
[recovered widest route](../../docs/content/benchlab/synthetic/two_chamber_tube/opening_points.md)
at 1.4 Å. Use the inputs already present at `be8ccef`. Keep the
channel and the separate pocket. No catalogue changes.

## Pairs and outcomes

Use the 44 checked segments and the [aperture study](../../docs/content/benchlab/synthetic/two_chamber_tube/apertures.md)
at 15 interior sixteenths. Match the saved positions, secants,
piece witnesses and selected areas. The earlier cuts already show
additional area in 26 of 30 planes and a change of sampled area
minimum. Ownership of every extra piece and its reach to the hull
are the questions here. Do not use the area minimum to select cuts.

Compare secants with half-spans of 1/16 and 1/8 of total arc length,
clipping the span at either endpoint. Hold positions fixed within
each pair. Separately add stations at 1/256 and 255/256 to challenge
the method near both mouth planes. Use the same half-spans there.
Report the extra four cuts apart from the original 30. Keep any
normal reversal, route recrossing or coplanar span visible.

On each cut distinguish the following.

* An opening somewhere on the plane.
* An opening on a piece of the same 3D channel.
* An opening reachable in the connected free piece containing
  the actual station.
* A change of area, number of pieces or owner with tangent scale.

A hit on a channel end is terminal access, not a new side opening.
A pocket exit cannot belong to a channel station. Do not assume
that two pieces of one 3D region communicate within a cut. Preserve
the pairwise results even if every comparison agrees.

## Independent checks

Authenticate the route, aperture archive and original model. Recheck
every segment and both endpoints. Repeat native clipping on the same
mesh with Python and Rust, one worker. Match parent features, registered
mouths, native nodes and hull patches to the independent topology by
physical witnesses. Retain source and query identity.

Construct the planar DFND partition directly as in the U. For a second
calculation, verify the frozen 3D power certificate against the model,
intersect its convex cells with each plane and reconstruct free
connectivity from their section edges. Check strict clearance on the
edges, preserve the free vertices and locate each part, its outlets
and the route station. Compare the full partition and its assignments,
including pieces with no reachable exit. These constructions share the
power-cell principle. They differ in clipping order and implementation.
Use the exact model and require agreement before interpreting any result.

Start with one central cut. Use one low-priority CPU, single-threaded
libraries and bounded stages as in the aperture protocol. A disagreement
requires review before changing DFND. A change of access between two
different planes is an observation to report. Keep conclusions specific
to the sampled positions, route, scales and probe. No interpolation,
universal threshold or continuous length follows from this study.
