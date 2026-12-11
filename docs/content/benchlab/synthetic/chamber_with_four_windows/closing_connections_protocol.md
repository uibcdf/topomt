# Follow chamber and arm connections as the probe grows

Test whether the open chamber regions omitted at the north and south
offsets retain access to the chamber after they lose access to
competing seeds. Use the two offsets and the five replay controls in
the [frozen geometric-vote study](geometric_votes.md). Use its
open cut, first registered sealed cut, chamber footprint, competing
seeds and inclusive relative-profile support in each case. The
competing seeds include mouth regions and the footprints of the other
sealed descendants.

## Sweep the fixed mesh

Query the strict DFN at increments of 1/1024 nm from the open cut to
the first registered sealed cut. Include the exact endpoints. For
each cut, match every surviving region to the local region containing
it at the open cut, using the existing all-atom witness check on
the common tetrahedron. Record each original region's survival and
each original adjacency pair for which at least one transition
survives. A surviving transition can use a face patch or seam.

For each original region, ask whether any of its descendants shares
a current wet component with a descendant of a frozen chamber seed.
Repeat for the competing seeds. Use the components of the current
graph so that distinct descendants of one original region cannot
provide a path by being projected onto the same node. Record the last
sample with each event and the following sample when it is absent.
If an event persists to the end, its upper endpoint is undetermined.
Require monotonically shrinking evidence and consistent original
ownership. Preserve any unresolved comparison.

## Evaluate a fixed addition rule

Start with the frozen inclusive relative-profile support. Add every
excluded region whose last verified chamber connection occurs at a
larger sampled radius than the first sample without a competing
connection. The separated intervals are the only basis for adding
regions. Keep all of the recorded selections as they are, including
the original support and any unqualified outcome.

Freeze the predictions independently of the geometry of the reference
box. Compare the new support with the stored independent volume
evidence and require connected support. A transfer passes if total
error decreases on both offsets and does not increase on any of the
five previous controls. Compare the omitted interior regions with
the exterior candidates, including the south offset's original hop
tie. The closure intervals are observations on the strict DFN across
this probe schedule. Physical scoring uses the already checked
reference boxes and volume bounds. A general chamber rule remains
under [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179).
