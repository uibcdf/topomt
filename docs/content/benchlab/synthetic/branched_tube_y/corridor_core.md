# Locate the fork from the three corridors

Three distinct mouths establish where a passage can end. The interior
junction has to be located separately. On the Y, minimizing the total
number of crossings from the openings placed a graph witness 4.44 Å
from the construction origin. This study tests whether the approaching
corridors provide a better spatial estimate.

## From a mouth to the interior

Start from a free point on each original opening and use the normal
pointing into the hull. At three depths, take a transverse section and
follow the centroid of the same reachable free patch. Verify that every
retained patch has no free contact with the hull in its transverse
plane. Fit a line between the shallow pair of stations and a second
between the deeper pair. Each set of three lines supplies one possible
center. Require enough agreement between the lines and test the complete
route from each mouth against all expanded atomic spheres.

The [protocol](corridor_core_protocol.md) fixes the section depths,
fit conditions and independent scoring. Its proposed positions depend
on the captured geometry. The known construction center is used
afterward to measure each error.

## The Y at two probe sizes

| Probe radius (Å) | Shallow-fit error (Å) | Deep-fit error (Å) |
| ---: | ---: | ---: |
| 2.35 | 0.940 | 0.144 |
| 2.40 | 0.888 | 0.157 |

Each error is the three-dimensional distance to the independent
construction origin. At 2.35 Å, both points lie outside each of the
three satellite regions that passed the earlier arm contact and
graph-witness tests. At 2.40 Å, the initial-band center from that
earlier study contains both geometric estimates.

```{figure} corridor_core_235.png
:alt: Top projection of the Y at 2.35 Å. Three checked corridor paths converge near the construction origin. The hop-based graph witness lies farther into a lateral region.

The left panel shows the three paths accepted for the deep fit. Gray
points mark atom centers. The right panel shows the same x–y projection
near the junction. The comparison uses three-dimensional distances.
```

## Transfer to other junctions

Both fits recover the reference center of the unequal-arm fork at
the construction coordinates. The fitted point stays there when
the west corridor is narrowed farther from the junction. The cuts
at one and two probe radii still give two distinct extents in each
geometry.

The matched bend tests abstention when the original component has
only two openings. A reserved west arm with a dogleg keeps the three
original openings and the same center. The distal transects on that
arm can aim away from the junction. An unsupported straight extension
should yield an unresolved approach.

In the dogleg control both extrapolations exceed the prescribed line
agreement budget. The method leaves the center unresolved. The
independent reference still finds all three original mouths and one
connected interior region around the intended junction.

The [turning-route experiment](../unequal_arm_junction/turning_routes.md)
finds a center inside the reference voxel of the dogleg. On the Y
at 2.35 Å, its estimate misses the declared location budget.
Here the deeper wall-centered fit remains the closer estimate.

## Recheck the physical boundaries

At both Y radii, all four sets of proposed sections isolate three
pieces with one original mouth each. Each cut encloses its proposed
point and the independent origin in the same central piece. The four
extents differ at each radius. A well-localized point constrains the
choice of boundaries while leaving several admissible extents.

The [earlier incidence study](../unequal_arm_junction/incidence_gate.md)
checks which arms meet a selected physical piece. Here we test that
condition again for boundaries proposed around the located point.
Point localization and delimitation of its spatial extent are recorded
separately.

## Reproduce the comparison

Download the {download}`Y at 2.35 Å <corridor_core_235_v1.json.gz>`,
{download}`Y at 2.40 Å <corridor_core_240_v1.json.gz>`,
{download}`unequal fork <../unequal_arm_junction/corridor_core_v1.json.gz>`,
{download}`narrowed fork <../junction_with_narrow_arm/corridor_core_v1.json.gz>`,
{download}`matched bend <../matched_lattice_bend/corridor_core_v1.json.gz>`
or {download}`dogleg control <../unequal_arm_junction/corridor_core_dogleg_v1.json.gz>`.
The [development record](https://git.uibcdf.org/MolI/topomt/src/branch/main/devguide/DFND/corridor_core_localization.md)
documents the solver, reference artifacts and the measured scope.
