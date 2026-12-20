# Protocol for the displaced junction and matched bend

Fix `input_v1.json` and the following comparisons before computing
native predictions. Use the strict open space for a probe center in
the closed atomic-center hull. Atoms occupy a rectangular lattice
except along three perpendicular arms. The corresponding bend fills
two lattice vacancies along the upward arm. Keep the original source
IDs at retained sites. The distances from the junction to the three
outer faces are 10, 7.5 and 5 Å. Treat the junction as a three-arm
case with a known construction point and a specified reference cut.

## Independent geometry

Check the corners of the atomic hull. At the declared radius, each
occupied lattice voxel is covered by its expanded atom, including
its edges and corners. Test the entire center-to-center segment of
each pair of axial vacancies against all atoms. Exclude diagonal
shortcuts with the occupied-voxel argument. Certify the full free
region and outlet inventory using the independent power-cell checker.
Remove the closed voxel at the construction point and match the
remaining corridors to their openings. For the junction, require three
pieces with distinct openings. For the bend, require two. Use the
free space clipped by that voxel as the evaluation zone. The latter
is a fixed geometric convention for scoring volume.

## Predictions

* Pass only the graph and unlabeled opening incidences to the existing
  terminal-triple separator. Keep the first valid cut and both
  thinning orders. Two exterior openings cannot seed a terminal
  triple. Record this as an inapplicable selector on the bend.
* Given a valid cut, use only native free witnesses, carrier geometry
  and original hull patches to infer axes, terminal positions and the
  extent of competing regions. Use the mouth-anchored section scan
  from the previous Y at spacings 1 and 0.5 Å. Keep each failed or short
  arm explicit. Verify each outward cap against the original hull
  openings and require one connected central remainder without
  outlets. Preserve the whole-region predictions.
* The prediction stage may use the atomic geometry and existing
  independent section tools. It receives neither the named terminal
  anchors nor the construction point, directions or reference box.
  Save the predictions before assigning names or scoring.

## Scoring

Require correct arm incidence. Compare the mean of the selected
graph witnesses with the withheld point within 2.5 Å. Compare the
farthest witness with the same point within 4 Å. For spatial cuts,
report point containment and independent connected outlet incidence.
Report separately the volume missed and the excess volume relative
to the reference voxel for each candidate that can be measured.
Use certified intervals no wider than 0.000001 Å³ for the reported
volume errors. Compare their sum on the same free-space model.
Claim an improvement only if the intervals separate. An unresolved
band or inapplicable selector remains visible in the results.

Run Python and Rust serially on the same input and check public
parents and mouths. Use at most one idle-priority CPU, 4 GiB of
address space and 120 CPU seconds per process, with a wall-time limit.
Stop for scientific review if the physical inventory and DFND disagree.
