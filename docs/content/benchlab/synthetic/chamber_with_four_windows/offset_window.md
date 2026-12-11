# Move the aperture within the east window

Translate eight atoms surrounding the east aperture by 0.625 Å north.
The straight arm and the shifted window use the same three probe
radii and the same central box. The
[registered experiment](offset_window_protocol.md) checks the shifted
passage, the four mouths and the central boundary against all atoms.

## The displaced passage opens and the chamber seals

At 0.9375 Å the original point on the east window is obstructed.
The exact all-atom check certifies a continuous path from the center
through the displaced aperture to the original east mouth. All four
mouths still reach the center. The central box has four distinct
windows and one connected region containing the center.

| Probe radius (Å) | Straight hull, components / mouths | Offset hull, components / mouths | Offset central box, components / windows |
| ---: | ---: | ---: | ---: |
| 0.9375 | 1 / 4 | 3 / 4 | 1 / 4 |
| 1.328125 | 8 / 0 | 9 / 0 | 1 / 0 |
| 1.40625 | 8 / 0 | 7 / 0 | 1 / 0 |

The open central volume falls from **16.555093 to 16.379056 Å³**.
The independent reference finds two additional sealed cavities
in the offset hull at this probe. Each has positive volume of
approximately **0.000132866 Å³**. Both lie outside the central box.
The only free region inside the box already belongs to the four-mouth
component, so the other two full-hull components cannot meet it there.
At both larger probes the reference certifies the entire central
boundary sealed and finds a single enclosed region inside it.

## Why the first estimator abstained

Python and Rust agree with the reference on all six component and
mouth inventories. At the offset open cut the independent checker
maps every saved DFN witness to the correct one of the three physical
components. The experimental chamber estimator requires a single
wet component filling the full open hull. The two cavities violate
this condition, and the estimator records `missing_open_component`
even though the four-mouth component is present.

The paired straight run applied both vote policies at the same three
radii. Including its two equal votes recovers 0.072198 Å³ with zero
excess. No chamber votes were produced on the shifted geometry.
The experiment identifies a case where the estimator would have to
operate on the lineage of one component while other sealed components
coexist. Whether an equal vote can contain exterior volume remains
open. [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

## Follow the four-mouth component

The [component lineage protocol](component_lineage_protocol.md) starts
from the unique four-mouth component and tracks its descendants. Python
and Rust reproduce the five earlier control predictions. On the offset
case they select exactly the independently located central void at
both closed cuts. The two small cavities remain in the complete graph.

At 0.9375 Å three regions tie in the initial hop comparison. All three
receive a strict arm vote from their relative profiles. Regions 9 and
16 are wholly outside. Region 4 lies wholly inside and contributes
**0.121869 Å³** of chamber volume. The straight-arm profile therefore
misclassifies that interior region. There are no equal profile votes in
this case.

| Open support rule | Central volume missed (Å³) | Exterior volume included (Å³) |
| --- | ---: | ---: |
| Strict hop distance | 0.135105 | 0.013235 |
| Include all initial hop ties | 0.013235 | 0.187071 |
| Raw mouth profiles | 0.013235 | 0.135105 |
| Relative mouth profiles, either tie policy | 0.135105 | 0.013235 |

The relative rule also includes a small exterior portion of a region
it selected before profile voting. This error is distinct from the
incorrect arm vote. The successful closed lineage establishes the
identity of the chamber across cuts. Its open boundary still needs a
more reliable criterion. The straight-arm calibration and its result
remain versioned alongside this failed transfer.
{download}`Component-scoped predictions <component_lineage_predictions_v1.json.gz>` · {download}`Component-scoped scores <component_lineage_scores_v1.json>`

The [whole-region error limit](whole_region_limit.md) identifies how much of
that error can be removed by a better selection and how much comes from
regions that cross the chamber boundary.

The [geometric vote experiment](geometric_votes.md) compares the frozen
rule with distances between free region witnesses and checks transfer
to a second displaced aperture.

## Inspect the results

The [worked notebook](inspect_offset_window.ipynb) compares the geometry,
the independent component volumes and the estimator's recorded outcome.
Save the four data files beside it to run it locally.
{download}`Notebook <inspect_offset_window.ipynb>` · {download}`Input <offset_window_input_v1.json>` · {download}`Predictions <offset_window_predictions_v1.json.gz>` · {download}`Physical reference <offset_window_reference_v1.json.gz>` · {download}`Scores <offset_window_scores_v1.json>`

```{toctree}
:hidden:

offset_window_protocol
component_lineage_protocol
whole_region_limit
geometric_votes
inspect_offset_window
```
