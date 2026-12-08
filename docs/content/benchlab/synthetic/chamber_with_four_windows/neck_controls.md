# Does the chamber boundary follow its neck?

Imagine opening more space between a chamber and one of its four mouths.
There are two ways to do it. Moving the narrowest section outward adds
space on the chamber side. Extending the passage beyond that narrow
section moves the mouth and preserves the chamber. Can a rule based on
graph distances tell which change occurred?

| Atomic structure | East neck | East mouth | Change from the wide chamber |
| --- | ---: | ---: | --- |
| Wide baseline | 2.5 Å | 7.5 Å | Original 94 atoms |
| Moved neck | 5.0 Å | 7.5 Å | Shrink the roof and floor atoms above and below the old neck |
| Long arm | 2.5 Å | 10.0 Å | Add 14 atoms around the extension of the east passage |

The positions in the table are measured east of the origin. The other
three necks and mouths keep their locations. The graph sees unlabeled
mouths. We fixed the rules, saved the native predictions for both new
models, then evaluated them against the independent atomic geometry.
[Registered protocol](neck_controls_protocol.md) · {download}`Atomic changes <neck_controls_input_v1.json>`

At 0.9375 Å all three independent references have one connected volume
and four distinct exterior mouths. The central volume is **16.555093 Å³**
in the baseline and long arm and **23.609514 Å³** with the neck displaced.
At 1.25 Å a probe in the latter chamber can travel past the old neck
along a strictly free off-axis segment. The four registered windows are
sealed. DFND identifies the central remnant among six voids in the moved
structure and eight in the long arm. At 1.328125 Å it follows both
fragments of the moved chamber. Python, Rust and the independent
validator agree on the component and mouth inventories at all nine cuts.

## Predicting the five ties in the original chamber

At 0.9375 Å the original chamber has five regions equally close in graph
hops to its central footprint and to a competing arm or mouth. The
reference puts three of them inside and two in the arms. We used those
five labels to calibrate two candidate rules. The first compares each
tied region's four distances to the mouths with the five known profiles.
The second subtracts the central footprint's distance to each mouth before
making the comparison. Both keep the strict interior. If the vote between
the two classes ties, the notebook shows results for excluding and for
including the unresolved region.

## Which predictions transferred?

Each entry below is a volume in Å³. Error adds the central volume missed
to the arm volume included. The last column compares predictions for the
baseline and long arm at identical physical positions in the old hull.

| Open support | Error on calibration | Error with neck moved | Error with arm extended | Volume changing membership when the arm extends |
| --- | ---: | ---: | ---: | ---: |
| Strictly nearer the footprint | 0.108298 | 0.108298 | 0.072198 | 0.180496 |
| Include all original hop ties | 0.072198 | 0.036099 | 0.036099 | 0.108298 |
| Four mouth distances | 0 | 0.036099 | 0.108298 | 0.108298 |
| Four relative distances, exclude tied votes | 0 | 0 | 0.072198 | 0.072198 |
| Four relative distances, include tied votes | 0 | 0 | 0 | 0 |

**Moving the neck.** The strip 2.5–5 Å east contributes 3.870102 Å³ to
the enlarged chamber. The remnant's footprint alone locates all of it.
Direct mouth distances recover the central volume and take an additional
0.036099 Å³ east of the new neck. The relative distances resolve all four
hop ties correctly in this structure.

**Moving the mouth.** Direct distances omit 0.072198 Å³ in the east
arm's central section and add 0.036099 Å³ beyond the north neck. The
relative rule correctly excludes the northern region. It gives equal
votes to two eastern regions, both of which lie inside the registered
chamber. Keeping those two reproduces the central volume and its spatial
support. Every tested rule excludes the new terminal layer.

Including the tied votes was specified before either control was scored.
It improves on the strict rule in both held-out structures. The unresolved
votes still matter. Only two held-out votes tied, both in the same arm
of one lattice. A differently shaped junction could put an equally
scored region outside the chamber. The decision about a general tie
policy remains open under [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179).

## Following the same physical space

The long-arm model preserves the accessible space at every position in the
old hull at the open probe. Its nearest added atom is at least 2.5 Å from
that hull and its expanded radius is only 2.1875 Å. Adding the new layer
can still change the Delaunay tetrahedra. We intersected the two meshes
in the old hull and integrated the probe-accessible volume selected in
only one of them. This detects a shift even when losses and gains cancel
in the total volume. The terminal extension has its own score.

## Inspect each arm

In the [worked notebook](neck_comparison.ipynb), choose a geometry and a
rule to see captured, missed and excess volume separately in the hub and
four arms. The ten fixed physical sections and the additional terminal
section in the long arm permit direct comparisons. To run the notebook
locally, download the three data files beside it.
{download}`Notebook <neck_comparison.ipynb>` · {download}`Graph predictions <neck_predictions_v1.json.gz>` · {download}`All-atom reference <neck_reference_v1.json.gz>` · {download}`Scores and spatial overlap <neck_scores_v1.json>`

```{toctree}
:hidden:

neck_controls_protocol
neck_comparison
```
