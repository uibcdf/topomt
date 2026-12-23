# Where does an elongated passage open?

A long, open trench and a narrow tube both give the probe room to
move lengthwise. From the middle of the trench it can leave straight up.
Inside the tube it must travel to an end. How much of the difference
can we measure on the features that DFND reports?

At a probe radius of 1.4 Å the [well](../blind_well_d6_r6/index.md) and
the [groove](index.md) each have one `Pocket` with one `Mouth`. The
[narrow tube](../straight_tube_narrow_dense/index.md) has one `Channel`
with two `Mouth` children. All three results use `shared_faces`.

## Compare three measurements on the same parent

1. **Elongation.** Imagine choosing probe centers uniformly throughout
   the habitable volume. Compare the standard deviations along their two
   widest principal axes. A ratio near one means comparable spread in
   those two directions. The third direction can still be very thin.
2. **Open share.** The probe center can leave through the free area $H$
   of the hull. It meets an atom at the curved wall of area $W$. We report
   $100H/(H+W)$. A probe moving randomly need not visit these surfaces
   in proportion to their areas.
3. **Location of the exits.** Divide the system into 3 Å strips along a
   given direction. Measure how much of each opening lies in each strip.
   The measured area follows the hull, including any tilt. No internal
   cuts contribute to it.

| System | Center volume (Å³) | Elongation | Free hull (Å²) | Wall (Å²) | Open share |
| --- | ---: | ---: | ---: | ---: | ---: |
| Well | 58.420 | 1.03 | 82.497 | 117.071 | 41.34% |
| Groove | 240.450 | 4.72 | 148.615 | 251.682 | 37.13% |
| Tube | 4.667 | 32.08 | 0.459 | 37.998 | 1.19% |

The groove and tube have very similar spread in the longest direction,
6.033 and 6.004 Å respectively. Their second spreads differ by nearly
a factor of seven. The well spreads about equally in the first two
directions, 2.599 and 2.525 Å, but only 0.260 Å in the third. In this
comparison a compact footprint and a large open share occur together
in the well.

## Read the openings in space

Open the [notebook](inspect_shape.ipynb) to compare the profiles. In the
groove each of the three middle strips contains 21.504 Å² of open area.
All three belong to the same opening. In the tube both mouths lie
outside those strips, one at each end. Their areas are 0.154 and
0.304 Å². The [independent exit controls](../local_exits_and_walls.md)
supply a complementary result. They establish a straight upward route
over the middle of the groove and rule out **any** side exit across
the central tube interval, even along a bent path.

The two grids place the cuts 1.5 Å apart. The distinction between
distributed and terminal exits holds on both. The number of occupied
strips depends on the grid. For the smaller well remnant at 2.2 Å,
the same mouth falls in one x strip on the first grid and two on the
second. These directions come from the construction of the cases.
An unknown or curved passage needs its own spatial frame.

## Change the probe and follow the split

| System | Probe (Å) | Parent | Center volume (Å³) | Elongation | Free hull (Å²) | Wall (Å²) | Open share |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| Well | 2.2 | `POC-1` | 1.185 | 1.76 | 10.315 | 11.809 | 46.62% |
| Well | 2.2 | `POC-2` | 0.241 | 1.66 | 2.278 | 2.613 | 46.57% |
| Groove | 2.2 | `POC-1` | 92.092 | 7.68 | 71.612 | 134.616 | 34.72% |
| Tube | 1.2 | `CHA-1` | 15.370 | 20.70 | 1.520 | 68.838 | 2.16% |

The groove retains a long open roof. The smaller probe in the tube
has more room and still uses the ends. In the well, the
[fixed positions](../blind_well_d6_r6/escape.md) track the original
parent into two open regions. Each has its own shape and wall atoms.
A single measurement on their union would mix the separation between
the two regions into the spread.

**Where could we place a probe?** For the larger well remnant the
centroid is near (0.852, 0.463, 7.045) Å. Every point in its numerical
enclosure is within 4.049 Å of atom 89 in the zero-based source map.
That atom excludes centers within 4.080 Å. It also contributes about
19.03% of the remnant's wall. Use the verified interior position B
for a point in this region. The centroid describes the distribution
even though the probe cannot sit there.

## What this comparison establishes

Neither depression traps a fitting probe from 1.4 Å upwards on the
fixed models. The spread ratio and the distribution of opening area
distinguish the two examples. Elongation alone would also select the
tube. A general rule for `Groove` still needs independent controls,
including depressions with varying depth, curvature and partial cover.
The current labels stay as reported by the method.

The [two bowls and groove study](../open_depression_depth.md) adds
physical entry depths and spans below the upper openings. It also
shows a small off-axis opening missed by all 13 fixed lines.

The measurements use the steric models received by the public queries.
For the tube the molecular reader gives an argon radius one binary64 step
above that of the stored reference. The original path passes on both
models. At both tube radii the volume loss is bounded by the volume
of the added atomic shells. For all six queries we matched each opening to its registered
mouth and verified the total free hull area against the boundary of the
volume calculation. The interval bounds quantify arithmetic uncertainty
on fixed inputs. See the [protocol](shape_protocol.md) for the tests
chosen before measuring.

## Run the comparison locally

Save the {download}`notebook <inspect_shape.ipynb>` and all six archives
in one directory. The notebook reads the precomputed integrations.

| System | Common probe | Second probe |
| --- | --- | --- |
| Well | {download}`1.4 Å <opening_blind_well_d6_r6_14_v1.json.gz>` | {download}`2.2 Å <opening_blind_well_d6_r6_22_v1.json.gz>` |
| Groove | {download}`1.4 Å <opening_surface_groove_14_v1.json.gz>` | {download}`2.2 Å <opening_surface_groove_22_v1.json.gz>` |
| Narrow tube | {download}`1.4 Å <opening_straight_tube_narrow_dense_14_v1.json.gz>` | {download}`1.2 Å <opening_straight_tube_narrow_dense_12_v1.json.gz>` |

```{toctree}
:hidden:

shape_protocol
inspect_shape
```
