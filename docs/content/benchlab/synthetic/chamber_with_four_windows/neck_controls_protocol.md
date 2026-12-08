# Move one neck or lengthen one arm

Does the inferred chamber boundary follow the east neck when it moves?
Does it stay in place when the exterior mouth moves on its own? Fix the
following comparison before running either new four-mouth structure.
The [earlier lineage experiment](lineage.md) supplies the wide baseline.
{download}`Registered inputs <neck_controls_input_v1.json>`

## Two changes to the wide structure

The lattice spacing is 2.5 Å. In the **moved-neck** structure reduce the
roof and floor atoms over the original east neck to the radii of the
central caps. The next intact neck plane is 5 Å east of the origin.
The eastern mouth remains at 7.5 Å. At the 1.25 Å probe we predict a
strictly free segment from the center, at height one eighth of the
spacing, past the original plane to 3.75 Å east. The new east and the
other three neck planes should be sealed. In the **long-arm** structure
append one regular layer at the east end. The east mouth moves from
7.5 to 10 Å. Its neck stays at 2.5 Å. Retain all original atom IDs.
The added atoms cannot reach the old hull at the 0.9375 Å probe.

Use the open cut at 0.9375 Å and the first sealed cut at 1.25 Å. At
1.328125 Å check the subsequent component inventory. Use independent
all-atom hull and central-box certificates to check the construction,
including four distinct exterior mouths at the open cut and their loss at
closure. Retain any failure of a geometrical prediction.

## Predict on the DFN before revealing the reference

Apply the existing junction and remnant rules on the original regional
graph. Keep both the strictly nearer open support and its version with
all tied regions. A missing unique junction or remnant withholds the
inference. Use strict free witnesses on the same tetrahedron across cuts.

Compare two hypotheses for the tied regions. Each uses the four minimum
hop distances from a region to the mouth regions. The **raw profile** sorts
these four distances. The **relative profile** first subtracts, mouth by
mouth, the minimum distance from the central footprint to that mouth and
then sorts the four offsets. This removes a common added approach length
when it affects each route to a particular mouth equally.

Calibrate each profile on the five known ties of the wide baseline. The
reference puts regions 6, 16 and 19 inside and 47 and 48 outside. For a
new tie compare the minimum sum of absolute coordinate differences to
each of those two groups of profiles. Include it when the central group
is closer and reject it when the arm group is closer. At equal scores,
retain both the support excluding the unresolved ties and the support
including them. Strictly nearer regions always stay inside the prediction.
The rules use unlabeled mouths. The numbered baseline labels serve only
for calibration. Store both backends' predictions before spatial scoring.
The baseline result measures calibration. The two new controls test transfer.

## Score the boundary for each arm

Use the registered window planes for evaluation. A central hub covers
half a lattice spacing on either side of the origin in both horizontal
directions. Divide each axial arm into an inner segment ending at its
neck and an outer segment extending to the hull. Keep the physical strip
from 2.5 to 5 Å east separate in every structure, and the terminal
extension from 7.5 to 10 Å separate in the long arm. These disjoint
interiors cover all accessible space. Outside them a nearest lattice
site with two nonzero horizontal coordinates carries an unchanged atom
whose expanded ball covers its half-voxel. Check volume reconciliation.

For each support report captured and missed chamber volume and excess
arm volume, by arm and in the hub. Score error as missed plus excess.
Report any split carrier without a resolved allocation. The moved-neck
prediction should gain volume in the registered east strip. Compare its
effect with the three other arms. In the long arm, test for equality of
the **physical selected space** on the old hull, accounting for different
triangulations, and report selected volume on the new extension. Equal
aggregate volumes alone cannot establish equality of spatial supports.
Report inconclusive comparisons. A profile improves on the strict rule
across the pair only if its error drops on each held-out structure. A
public chamber designation is a separate scientific decision.
[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)
