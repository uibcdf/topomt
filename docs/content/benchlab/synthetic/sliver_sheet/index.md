# Near-planar argon sheet

Can DFND distinguish real passages through a nearly flat sheet from false
openings caused by thin tetrahedra? This sheet has 36 argon atoms laid out
on a square grid at 3.5 Å spacing. Their heights span just 0.554 Å. Four
centers already span a solid tetrahedron, so the convex hull is thin and
three-dimensional.

| Probe radius | Independent result inside the center hull | Public DFND result |
| ---: | --- | --- |
| 0.5 Å | 25 separate probe-center regions, each reaching an upper and a lower hull patch | 25 `Channel` features with two `Mouth` children each |
| 1.4 Å | No free point in the hull | Empty. The original mesh retains all 127 solid tetrahedra in the dry graph. |

## Independent geometry

The radius assigned to each argon atom is 1.88 Å. A probe center must stay
strictly farther from every atom center than the sum of their radii. At
1.4 Å the expanded balls cover the whole bounding box, including the finite
convex hull. At 0.5 Å the vertical line through each grid square's center
is clear. The vertical grid planes are fully covered, so a probe center
cannot move between squares without leaving the hull. Within a square, all
free points connect to the central line. The covered walls and the thin
hull leave one connected upper opening and one connected lower opening per
square. Once outside the hull the probe can move around the sheet.

The [system notebook](system.ipynb) draws the input from above and from the
side and checks the geometric inequalities used to count those regions and
openings. It uses the {download}`frozen v1 PDB <../../../../../topomt/data/synthetic/sliver_sheet.pdb>`
and the {download}`exact reference checker <reference.py>`.

## What reaches Topography

The [DFND notebook](dfnd.ipynb) runs `shared_faces` with `min_size=0`. At
0.5 Å it checks the clearance and grid square of every local region witness
and the supporting hull triangle of every hull-face witness. On the original
mesh that covers 283 region witnesses and 62 hull-face witnesses. Some
physical openings span more than one triangle. The notebook follows those
pieces into the 50 public mouths and checks their ownership by the 25 public
channels. At 1.4 Å it checks the full dimension, atom support and face
adjacency of the retained dry tetrahedra.

The checks use the actual coordinates and radii that DFND receives. The
grid square and the upper and lower surfaces identify each passage. This
study measures connectivity and mouth ownership. Aperture areas and free
volumes require their own geometric references.

```{toctree}
:hidden:

system
dfnd
```
