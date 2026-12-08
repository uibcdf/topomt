# How far does a channel junction extend?

Freeze two explicit atomic-ball models before receiving their DFND graphs.
Fill every integer lattice site of the box with one sphere except the sites
on the specified inclusive vacant segments. Assign atom IDs in lexicographic
order of occupied sites. Coordinates and radii are exactly representable in
nm. The eight occupied corners determine the hull. Use the entire hull.

Independently check the free axial segments against all expanded atoms and
every occupied half-spacing voxel against its own atom. Verify that diagonal
contacts of vacant voxels outside a shared face touch an occupied voxel.
Removing the closed half-spacing box about each specified junction should
separate the named arms. In the paired control there should also be a free
connector between the two boxes. Check the global finite component and four
connected hull openings using the independent power-cell validator and named
mouth anchors. Record the limits and any unavailable results.

On the original Y and both new atomic DFNs, infer candidate regions before
reading spatial witnesses or reference coordinates. For each triple of
mouths compute the largest of its three pairwise hop detours through each
region. Take the union of all minima for the four triples (one triple for the
Y). Starting with zero extra hops, enlarge each triple's band by the same
integer excess over its own minimum. At each width find the connected candidate
regions, remove them in a copy and retain every residual piece and its boundary
incidences. Stop widening when the band touches any terminal support.

The first qualifying band must keep one complete mouth in each terminal
piece, link each such piece to one junction, and yield a connected tree
with degree at least three at every junction. A residual piece touching
two junctions supplies an internal arm. Record isolated, single-junction
and ambiguous pieces. The expected degree or the reference centers do not
select the width. Record every tested width even if none qualifies.

Starting at the first such band, retain all triple minima. Test deleting
one region at a time in decreasing distance from these minima, with ascending
and descending region ID as two tie orders. Repeat until stable. Each removal
must preserve connected junction supports, terminal assignment and internal
connections. Compare the two supports, retained mouths, any bypasses and
the extent of free witnesses. For the Y keep the independently specified
origin, distal anchors and previous spatial tolerance of 2.5 Å. For the
atomic controls use each reference box (half-width 1.25 Å) and its labeled
incident arms. Evaluate witness positions and full supporting tetrahedra
separately. A free witness supplies one point in a region. The tetrahedron
encloses the whole region and may include substantial solid space. Preserve
unresolved widths and disagreements with the reference.
