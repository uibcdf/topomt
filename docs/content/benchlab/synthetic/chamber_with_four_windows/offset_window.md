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

## Which void contains the center after the windows close?

In the shifted chamber, `VOI-1` at 0.9375 Å and `VOI-1` at 1.328125 Å
occupy different spaces. The first is a tiny cavity outside the central
box. The second contains the origin, which belonged to the open channel
at the smaller radius. Each feature ID identifies a finding in one
calculation.

To follow the space, keep the atoms fixed and increase the probe radius.
Every position available to the larger probe center was also available
to the smaller one. A path that fits the larger probe also fits the smaller
one. That places each new connected region entirely inside a single earlier
region. We checked a point from each new region against the previous
geometry to identify that earlier region.

| Radius (Å) | Feature containing the origin | Straight geometry | Shifted geometry |
| ---: | --- | --- | --- |
| 0.9375 | `CHA-1` | One channel with four mouths | One channel with four mouths and two separate voids |
| 1.328125 | `VOI-1` | All eight voids come from the channel | All nine voids come from the channel. Both earlier voids have disappeared. |
| 1.40625 | `VOI-1` | Each of the eight voids retains one connected region | Seven voids remain. The previous `VOI-7` and `VOI-8` have disappeared. |

In the last row of the shifted geometry, **the new `VOI-7` comes from
the previous `VOI-9`**. Comparing counts alone would miss that change.
These observations locate the changes between the sampled radii. The
exact radii of closure and loss of fit remain undetermined by these
three samples.

### Read the correspondence

Download the {download}`shifted results <wet_offset_windows_v1.json.gz>`
and the {download}`straight results <wet_straight_windows_v1.json.gz>`.
Run this example in the directory containing the downloads.

```python
import gzip
import json

with gzip.open('wet_offset_windows_v1.json.gz', 'rt') as stream:
    opened, middle, final = json.load(stream)['profiles']

print([row['matches']['center'] for row in (opened, middle, final)])
print(final['from_previous']['VOI-7'])
```

The first line gives `['CHA-1', 'VOI-1', 'VOI-1']` and the second gives
`VOI-9`. The `public` records contain the features read from `Topography`
at each radius. BenchLab adds `matches` and `from_previous` using the
independent reference. Both geometries use the supplied coordinates
and atomic radii directly through the DFND adapter.

At the smallest radius, each channel has four mouths covering eight
free hull patches. We checked the distances and first-exit probabilities
for every channel region and mouth, including paths across coplanar
faces with different triangulations. There are 57 local channel regions
in the straight case and 62 in the shifted case. These checks identify
the connected space and its exits. Delimiting the chamber inside the
open channel is a separate question.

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
