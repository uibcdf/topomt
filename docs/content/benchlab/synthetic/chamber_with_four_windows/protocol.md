# Four windows around a crossing or a chamber

Use the [original four-arm crossing](../four_arm_crossing/index.md) as the
matched control. In the chamber variant reduce the radii of the atoms just
above and below the origin from 1.25 to 0.625 Å. Keep all 94 centers, atom
IDs, other radii, terminal arms and exterior faces fixed. The full domain is
the closed atomic-center hull. An atom touching the probe excludes its center.
The [fixed input](input_v1.json) gives both source identities and eight
exactly representable probe radii in nm.

## Independent predictions and measurements

Let the lattice spacing be $h=2.5$ Å. Register four interior necks on
$x=\pm h$ and $y=\pm h$. The central box is the entire hull between those
planes, including its original roof and floor. Register the origin, the
four axial neck centers and the four original mouth centers.

1. At 0.9375 Å expect one connected volume with four distinct exterior
   mouths in both systems. In the central box expect four distinct windows,
   each containing its registered neck center. Verify mouth and window
   incidences using independent full-hull and clipped-box certificates.
2. Predict complete closure of the neck planes at 1.25 Å. Each plane has
   one vacant lattice site surrounded by four unmodified in-plane atoms.
   Every point of the vacant site's square tile lies within $h$ of at least
   one of those four centers. All other tiles have an atom at their center.
   Below closure the axial segments pass through all four necks. Check the
   lattice assumptions, the paths and the equality case.
3. Predict that the origin of the crossing touches an atom at neck closure.
   The origin of the chamber should still fit up to first contact at 1.875 Å.
   On every cut, measure central **total volume**, the **largest connected
   volume**, and the volume of the component containing the origin when it
   fits. Retain every off-center component, including any that outlives the
   origin. Give bounds on the last radius supporting any central free volume.
   Attribute continuous intervals only where geometry or nesting proves them.
4. Use the independent all-atom power-cell validator and its checked volume
   integral. Require outward bounds at most $10^{-6}$ Å³ wide for the total
   and each component of the central box. A clipped boundary is an internal
   measurement surface. Exterior access always refers to the full hull.

## Graph prediction and spatial evaluation

Build strict DFNs for the same atomic model and radii with both backends.
Infer candidate junctions and degrees from the original graph and its mouth
incidence **before** locating any named point or evaluating a spatial cut.
Reuse the [terminal-triple detour rule and both thinning orders](../four_arm_crossing/protocol.md).
When no band qualifies, retain that outcome. Keep enclosed components in
the comparison when the necks close.

Compare the public families, number and ownership of mouths, center fit and
component inventories with the reference. At the open cut score the inferred
band against independently integrated free volume inside and outside the
central box. Keep ties and incomplete memberships visible. If a tetrahedron
contains several wet regions, allocating its whole volume to each would
double count it. Withhold that band score unless the assignment is resolved.
At closed cuts compare the central volumes by connected component without
assuming that graph and reference identifiers coincide.

Two degree-four supports may enclose different central volumes and persist
over different probe radii. Overlapping volume bounds, different reference
and DFND inventories, or a band that cannot separate the four arms all
remain reportable outcomes. Review any proposed change of motif or
classification with the maintainer under [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179).
