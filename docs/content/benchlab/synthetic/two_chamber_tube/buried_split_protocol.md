# Keep the tube and change the tetrahedra

## Predictions before the graph queries

Use four [registered controls](closure_refinement.md) from the early
tube. The {download}`new input <buried_split_v1.json>` adds four interior
balls around the throat at $x=-0.25$ nm. Verify containment with exact
squared distances. Expanding every radius by the same probe preserves
containment, and the center hull is unchanged. The complete space of free
probe centers should therefore be identical on the 16- and 20-site inputs
for every probe radius.

The four inserted centers average to the throat center. Verify affine
independence and a strictly empty circumsphere relative to all remaining
centers. This forces a particular tetrahedron in the ordinary Delaunay
mesh. The two prescribed axial points are interior to this tetrahedron.
They communicate at the starting probe of 0.215 nm. When the interior
ring closes, the plane separating them is covered even though they both
remain free. Verify the full local partition independently. Expect one
local region to yield two descendants in distinct finite components.
The reference must be checked before testing the new graph search.

## Search contract

Freeze the rule before native replay. Use the same strict Python mesh
for every probe of one input, one worker, positive clearance and all
atomic balls. Keep the original 20-query schedule and the bounded
eight-query second pass. Use only finite component membership and terminal
incidence for selection. Identify the initial mouths with disjoint sets
of hull triangles, keyed by their three source atom IDs. Require each
surviving opening to have a unique original owner by containment. Stop
unresolved on overlap, duplication, unsupported incidence or a new face.
Keep query-local regions in separate groups even when their four atoms
agree. Keep the interior split independent of any decision to refine.
Do not expose the central tetrahedron, throat plane, offsets, validator,
previous observations or expected probe to the selector.

Compare with the frozen single-region-per-tetrahedron search on the new
meshes. It must abstain when it encounters a split. Compare the new
sequence of probe radii and observed communication states to the archived
unmodified tubes after selection. The wide throat-first case should need
no refinement. The narrow split and reverse order should take four and
three extra observations, respectively. True coincidence should use all
eight and leave the ordering unresolved. Select a side partition only
for a witnessed two-mouth split.

## Acceptance and limits

- Independently check the first threshold bracket, the free room centers,
  mouth identities, wet ownership and hull patch incidence at the start
  and both final endpoints in every control. Check both local anchors
  and the complete central tetrahedron at each of these radii.
- For both selected splits, map each later region into its unique original
  parent by witness containment in the same tetrahedron. Verify those
  parents independently on each full-dimensional cell. Record flats,
  actual surviving crossings, transitions and extinctions separately.
  Check which end each descendant reaches. Compare direct transfer with
  transfer through the last connected probe.
- Inspect the original graph after withholding transition and extinct
  regions and cutting any direct links between surviving opposite owners.
  Check whether the two original terminal supports remain connected.
  Also test removal of the central parent alone. Preserve alternative
  routes and report redundant parts of a cut. Never infer a general
  separator or public chamber rule from this one construction.

Keep the original results unchanged. This numerical mesh experiment uses
artificial nested balls. It does not model a change of conformation or
give a general claim about molecular accuracy.
