# Which shape windows can be inferred?

The [fixed-window comparison](index.md) supplies measurement windows
on the two bent trenches. Here the calculation receives the atom
geometry and the captured pocket. The archived windows and prisms
serve as independent checks after the course and its runs have been
inferred.

## Find spans with consistent shape

On a free section half a probe radius below the mouth, use the
longest shortest path on the graph of internal free edges. Check the
entire path for all-atom clearance and probe-center access on the
original pocket. Measure transverse width at half depth. For each
short segment, compare the width and depth bounds using secants of
one, two and four probe radii on each side.

A segment supplies a shape candidate if the three scales agree on
the ordering of depth and width and their forward directions lie
within the same directional tolerance. The tolerance requires a
squared cosine of at least 4/5 for every pair of directions.
Adjacent segments with the same label can form a run. The lower
bound of the run's length must exceed its greatest upper width.
Short votes, overlapping width and depth intervals, and disagreement
in direction remain visible in the receipt.

## Check the assigned volume

Fix three physical stations in each qualifying run. Use the
connected patch containing its course at each station to measure
the supported volume. Subdivide the same space with two extra cuts
and check that regrouping the refined parts recovers the original
volumes and mouth incidence. Compare the measured extents with the
withheld clear prisms, the narrow end and the elbow witness.

Both inferred bends recover **100% of the middle half** of each
held-out prism. The whole clear prisms have different coverage:
15/16 for the cleft in both cases, 13/15 for the right-angle groove
and 29/30 for the oblique groove. In both layouts the groove
leaves the independently clear box at the narrow end unassigned.
The elbow witness stays in the remainder and the two observed
supports are disjoint.

| Bend | Cleft (Å³) | Groove (Å³) | Unassigned (Å³) |
| --- | ---: | ---: | ---: |
| Right angle | 536.97 | 1499.22 | 648.55 |
| Oblique taper | 653.15 | 1493.77 | 1053.26 |

These are volumes for the probe center at 1.25 Å. They agree
within the computed bounds across the two partitions. The
inferred runs cover different lengths than the supplied
reference windows, so their attributed volumes differ.

The existing transitional cut adds an abstention control
with independently bounded width and depth of comparable size.
Its depth interval is approximately 6.09–6.50 Å and its width
interval is 5.93–7.66 Å, with outward rounding. Five isolated
segments support a cleft vote. Each is shorter than its upper
width bound. The control yields zero qualified shape runs.

## Transfer to a pentagonal mouth face

Remove the remote corner of the right-angle trench to produce a
pentagonal roof. An exact coverage check verifies that atoms seal the
added sloping side. Both clear reference prisms stay inside the
modified hull. Recover the course from the actual inset polygon
below the roof and check every segment against the atoms.

Each of the two inferred shapes again recovers the middle half of
its independent clear prism in both arrangements. The elbow and
far end stay outside the groove assignment. On the captured pocket,
`get_feature_shape_extents` reads **536.97 Å³** for the cleft,
**1499.22 Å³** for the groove and **648.55 Å³** unassigned. The
supporting atoms and the original opening accompany each group.
The original right-angle control yields the same volumes within
the computed bounds. The removed corner was outside the free space.

The [corner cavity](../edge_cavity/folded_frames.md) has one physical
opening at both measured radii. As the probe grows, its center loses
access to two supporting planes while the opening stays connected.

| Probe radius (Å) | Supporting planes | Verified fold crossings |
| ---: | ---: | ---: |
| 1.1 | 3 | 2 |
| 1.4 | 1 | 0 |

The three-plane case leaves the width and depth at its bends unresolved. In the thin-tube control,
two distinct openings each use one plane. The choice of one mouth
for a course requires an explicit decision on that support.

{download}`Pentagonal, folded and competing mouth controls <mouth_charts_v1.json.gz>`

```bash
out=$(mktemp -d)
python -m devtools.benchlab.mouth_chart_transfer "$out/mouth-charts.json.gz"
```

## Replay

- {download}`Inferred right-angle windows <inferred_right_angle_v1.json.gz>`
- {download}`Inferred oblique windows <inferred_oblique_v1.json.gz>`
- {download}`Ambiguous transition <inferred_transition_v1.json.gz>`
- {download}`Parent-level readback <inferred_readback_v1.json.gz>`

The readback reconstructs the two captures and uses the public
`Topography` partition, center volume and route queries. For each
pocket it returns the cleft and groove observations with their
absolute volumes and the unassigned parent volume. The tested
snapshot retains the observations under pm and after renaming the
pocket and mouth. The reader is a BenchLab prototype for the
tested frame. The inferred spans are local observations of the
registered pocket.

```bash
out=$(mktemp -d)
python -m devtools.benchlab.inferred_course_extent right_angle "$out/right_angle_v1.json.gz" --measure-volume
python -m devtools.benchlab.inferred_course_extent oblique "$out/oblique_v1.json.gz" --measure-volume
python -m devtools.benchlab.inferred_course_extent transition "$out/transition_v1.json.gz"
python -m devtools.benchlab.inferred_course_extent readback "$out/readback_v1.json.gz" --readback-panel "$out"
```
