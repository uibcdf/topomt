# Finding the chamber when its four windows close

At a probe radius of 0.9375 Å the crossing has four exits. At 1.25 Å the
necks close and seven voids remain. Which one was at the junction? How
much of the original open chamber can we recover from that void?

The compact crossing and the widened chamber serve as known controls.
The third structure changes just the atom above the crossing. Its original
lower cap still excludes the probe center from the origin at 1.25 Å. We
recorded the selections for all three structures before computing the
independent spatial reference for this asymmetric case.
[Registered experiment](lineage_protocol.md) · {download}`Atomic change and probe schedules <lineage_input_v1.json>`

## From the open junction to its sealed descendants

Start at the four-region junction identified by distances to the four
mouths. Increase the probe until all mouths have closed. For every surviving
local region, locate a strictly free point from that region in the
smaller-probe graph, on the same source tetrahedron. As the probe shrinks,
the whole connected region fits inside a unique parent. A tetrahedron can
have multiple parents for its different local regions, so the four atom
identities alone cannot tell us the answer.

The **footprint** of each void is the set of open regions reached by this
mapping. Only one of the seven footprints intersects the junction in each
structure. This selects the remnant without a central coordinate, a chamber
size threshold or labels on the four mouths. Repeating the selection with
the 1.25 Å cut withheld gives the same open footprints at the next sampled
closure, 1.328125 Å.

At 1.25 Å the asymmetric structure retains **3.924114 Å³** in its central
void. The independently checked volumes at the same cut are 1.708605 Å³
for the compact crossing and 6.139624 Å³ for the widened chamber. The
other six voids lie in the arms. Even at 1.5625 Å the asymmetric structure
still has 0.222161 Å³ of central space. It is dry at 1.796875 Å. Those two
samples bracket its extinction. An intervening split in the asymmetric
structure could fall between sampled radii.

Across all 30 combinations of structure and radius, the two DFND backends
agree with the independent number of hull components and their mouth counts.
At every sampled closed cut the selected lineage contains all central
components and excludes every arm component. The closed boundary of the
reference box keeps inside and outside separate. Strictly free witnesses
locate each component, and independent volume integrals check its size to
within $10^{-6}$ Å³. This also identifies the four central fragments in the
compact case at 1.4453125 Å and in the wide case at 1.9140625 Å.

## Measuring the open boundary

The independent reference counts every position between the four window
planes where the probe center can fit. A selection can recover more of
this volume by extending into an arm. **Coverage** measures the fraction
of the reference volume recovered. **Purity** measures the fraction of the
selected volume inside the reference.

| Open support at 0.9375 Å | Regions | Compact coverage | One-cap coverage | Wide coverage | Excess in each case (Å³) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original junction | 4 | 81.33% | 82.63% | 83.28% | 0 |
| Footprint of the sealed remnant | 7 | 98.00% | 98.42% | 98.69% | 0 |
| Strictly nearer the footprint | 10 | 99.00% | 99.21% | 99.35% | 0 |
| Nearer or tied | 15 | 100% | 100% | 100% | 0.072198 |

Distance here counts region-to-region hops. Every arm remnant and every
mouth region competes with the central footprint. The ten strictly nearer
regions leave **0.108298 Å³** of the chamber unclaimed in each structure.
Five regions are equally close to both sides. Taking all five recovers
the missing volume and adds **0.072198 Å³** from the arms. Purity then
ranges from 99.34% to 99.57%. The full and coarse schedules give identical
open selections and scores.

The footprint supplies a way to find and follow the central space even in
the compact crossing. Its presence alone therefore cannot distinguish the
compact crossing from a widened chamber. The five tied regions mark the
remaining boundary question. A test on a different arrangement of arms and
necks is needed before choosing a general rule for a `Chamber` motif.
[Open scientific decision](https://git.uibcdf.org/MolI/topomt/issues/179)

## Explore the selections

Choose a structure and a probe schedule in the [worked notebook](track_chamber.ipynb).
To run it locally, save the notebook, frozen predictions and scores beside
one another. The two reference downloads give the underlying topology and
volume intervals for the 30 profiles.
{download}`Notebook <track_chamber.ipynb>` · {download}`Frozen graph predictions <lineage_predictions_v1.json.gz>` · {download}`Spatial scores <lineage_scores_v1.json>` · {download}`Original reference <reference_v1.json>` · {download}`Supplemental reference <lineage_reference_v1.json>`

```{toctree}
:hidden:

lineage_protocol
track_chamber
```
