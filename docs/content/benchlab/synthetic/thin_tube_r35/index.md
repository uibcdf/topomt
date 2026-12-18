# Thin tube with a 3.5 Å nominal radius

Does the widest of the four narrow tubes retain its passage at 1.4 Å? Six rings of seven argon atoms sample a nominal radius of 3.5 Å and length of 16 Å.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/thin_tube_r35.pdb>`.

The smallest axial clearance is about 1.42394 Å. This places the 1.4 Å probe close to obstruction of the axis. The exact reference inventories openings and enclosed regions on both sides of that clearance.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 0.4 | 1 | 4 | 1 `Channel`, 4 `Mouth` |
| 0.7 | 1 | 2 | 1 `Channel`, 2 `Mouth` |
| 1.4 | 1 | 2 | 1 `Channel`, 2 `Mouth` |
| 1.7 | 4 | 0 | 4 `Void` |

At 0.4 Å one region touches both ends and two side openings. At 0.7 and 1.4 Å the same end-to-end axis is clear and the two end openings remain. At 1.7 Å the midpoint is still free, the axis is obstructed and all four surviving regions are enclosed.

Which part of the channel retains the midpoint? We located the same center
and the same two axial endpoints on both strict DFND backends. At 1.4 Å the
center reaches two distinct openings, one at each end. At 1.7 Å the probe
overlaps atoms at both endpoints while the center belongs to the closed
region labeled `REG-1` in the independent reference. One fixed witness from
each of the four closed regions maps back into the single 1.4 Å channel.
Following these positions gives a physical correspondence across radii even
when component IDs change.

## Where can the probe leave sideways?

The smallest probe can cross the entire tube. It can also leave through
the side, yet **every end-to-end path must cross a band with closed
sides**. The two observations describe different parts of the passage.

Use the [boundary query](../../../user/reading_topography.md#can-the-probe-cross-the-tube-without-going-outside)
on each strict result. The two ends consist of hull triangles supported
entirely by atoms 0–6 and 35–41 respectively. The rest is the lateral
boundary. Several free patches can make a single opening.

| Probe (Å) | Lower end patches | Upper end patches | Additional side openings | Passage inside the hull |
| ---: | ---: | ---: | ---: | --- |
| 0.4 | 2 | 3 | 2 | Connected |
| 0.7 | 2 | 3 | 0 | Connected |
| 1.4 | 1 | 1 | 0 | Connected |
| 1.7 | 0 | 0 | 0 | Neither end admits the center |

At 0.4 Å, straight radial tests from the origin along positive x and
positive y are both blocked. Move along the axis to the heights of the
two lateral opening points saved in the reference. The horizontal
segments below are clear along their full length against all 42
expanded atoms. Coordinates here are rounded to five decimal places.

| Height z (Å) | Start (x, y) (Å) | Exit (x, y) (Å) |
| ---: | ---: | ---: |
| −6.38421 | (0, 0) | (0.69886, −3.17232) |
| +3.20741 | (0, 0) | (2.84094, −1.44679) |

To test the middle of the tube, clip the reference hull to
−1.5 ≤ z ≤ 1.5 Å. The 24 intersected facets give 48 triangles.
Subdivision yields 297 smaller triangles. For each, one expanded
atom covers all three vertices and hence the entire triangle by
convexity. This covers the original lateral boundary throughout
the band. The cutting planes remain open to axial travel.

Both terminal rings lie beyond the band on opposite sides. Continuity
therefore forces every crossing to traverse it. Enlarging the probe
preserves the lateral barrier, although at 1.7 Å the crossing itself
is gone. The 3 Å width was chosen for this check. The full extent of
the barrier could be larger.

The [system notebook](system.ipynb) shows the geometry and reference checks. The [DFND notebook](dfnd.ipynb) replays the native and public comparisons.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```
