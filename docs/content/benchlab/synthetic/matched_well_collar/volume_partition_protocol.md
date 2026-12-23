# Follow the starting pocket volume as the probe grows

Reuse the two [frozen well geometries](protocol.md), exact dyadic
coordinates and atomic radii. At `3/32 nm` select the sole open
Pocket in each well. Use its free-center volume as the fixed
denominator. Replay the same atoms and mesh at `3/32`,
`15/128`, `17/128`, `19/128` and `5/32 nm`.

The fitting sets are nested. A connected component of free centers
at a larger probe belongs wholly to one component at each smaller
probe. Follow the complete adjacent component inclusions, keeping
result identities. A feature ID or an atom overlap alone does not
establish an inclusion. From each selected parent's descendants
measure three disjoint contributions to its starting volume:

* **Open:** positions that still fit and reach at least one physical
  hull opening.
* **Enclosed:** positions that still fit and have no hull opening.
* **Lost fit:** the original center volume minus all fitting
  descendants. Subtract opposite endpoints of the outward bounds.

Compare the public `Topography` balance and component IDs with
the independent topology and component volume enclosures on the
same full hull. Require independent volume widths of at most
`1e-9 nm³` and overlapping bounds for each class. Require an empty
class to give exact zero. Read the balance on the checked strict
Python and Rust networks.

## Predictions and an additional choice of parent

At the intermediate probe the uniform well retains ocean access
and the collared well retains enclosed volume. At `17/128 nm`
both have two sealed interlayer regions. At `19/128 nm` the
uniform well retains both. The collared well retains its lower
interlayer region but loses the upper one.

For the last prediction, examine the upper slab with
`1/4 ≤ z ≤ 1/2 nm`. Every horizontal point is within `1/4 nm`
of an atom in each bounding layer. Up to `z = 23/64 nm` the
ordinary lower layer covers the slab at the expanded radius
`35/128 nm`. Above that plane the upper layer covers it. Use the
enlarged cardinal atoms around the opening, at expanded radius
`37/128 nm`, and the ordinary atoms on the remaining complete
tiles. The lower interlayer center retains positive clearance.

At `17/128 nm` also select just the upper void in each well,
using the point `(0,0,3/8) nm` and its public owner. Do not
include the sibling in its starting or surviving volume.
Compare the lineage at `19/128 nm` with all-atom locations of
descendant witnesses at the selection radius. Confirm that the
collared upper void's original volume is all lost, even though
the other void remains. At `5/32 nm` both complete hulls are
covered and every selection has lost all fit.
