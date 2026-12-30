# Transfer the transverse support rule to a lateral recess

This [#178](https://git.uibcdf.org/MolI/topomt/issues/178) and
[#179](https://git.uibcdf.org/MolI/topomt/issues/179) comparison uses the
archived 233-atom [lateral trench](trench_and_recess_controls.md).
Use the two open probes, 0.9375 and 1.09375 Å, and the exact-contact
probe at 1.25 Å. The archived all-atom checks give the recess behind
the neck, the original openings, and the expected access and walls.

## Inputs and controls

Use the straight exposed course between the west and east stations.
Take the two endpoint planes perpendicular to that course. Use the
two station sets already fixed for the unequal-arm bend, at fractions
1/16, 1/2 and 15/16, and at 1/8, 3/8, 5/8 and 7/8. Locate the
connected planar patch from the original straight course and check
the selection with any sampled section and all sampled sections.

Make two comparisons while the neck is open. In the first use only
the two endpoint planes. In the second add the independent separator
$y=2h$ through the neck. The route through the neck to the recess lies
inside the longitudinal band. The first arrangement therefore admits
the recess witness in the connected part visited by the course. The
second can assign parts on either side of the known separator.
Supplying the plane tests a support rule with a known boundary. Its
location comes from the reference and is not supplied by a fit.

Use a clear test prism from $x=-2h$ to $2h$, $|y|\le 3h/4$,
and $-15h/16\le z\le0$. Check the entire prism against all atoms at
each probe radius. This tests whether the support preserves the clear
space along both ends of the exposed course. Measure depth and width
on the supplied course separately from connectivity.

## Read back the support and check closure

When the neck plane is supplied, measure the selected course parts,
the verified distal parts, their overlap and the remainder. Verify the
distal volume against the independent bounds. At both open radii the
recess and course share one native parent and one physical opening.
Report how one sampled section and repeated sections differ across
the known neck. Retain any positive overlap.

At 1.25 Å the complete neck plane is blocked and the recess centre
remains free in an enclosed region. Verify the two independently
bounded volumes, the course and mouth, and the inaccessible neck
through the public queries. Use the old source atom IDs and preserve
the distinction between whole-parent wall areas and the separate
areas on the two sides of the neck.

Save and reload each captured Topography in a trusted local snapshot.
Recover the public feature and aperture identities, supports, original
wall atom IDs and area intervals. Compare the public neck and route
measurements with the archived paired reference. These comparisons
qualify the tested support while retaining the original registered
families.
