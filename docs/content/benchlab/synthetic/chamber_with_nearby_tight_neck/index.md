# A chamber with a nearby tight neck

The [mixed-profile channel](../chamber_with_taper_and_local_neck/index.md)
has a narrow east section at 5 Å from its center. Here that whole atomic
layer moves inward to **4.21875 Å**, leaving only **1.71875 Å** between
the tight neck and the chamber window. The chamber window stays at
2.5 Å. The 108 atoms keep their radii and source IDs. The hull remains
the same box.

## Two ways to choose a local reference

The [registered study](protocol.md) tests the area at each constriction
against the volume-based mean area of its preceding span and against
the smaller mean of its two adjoining spans. The preceding-span
comparison asks whether the section is narrow relative to the chamber
side. A two-sided comparison also requires a contrast with
the arm beyond that section. Both use the bounded area over the entire
constriction-position interval.

At the true window the accessible area is enclosed by **0.405–0.421 Å²**.
The preceding and following spans have mean areas of about **0.924**
and **0.265 Å²**, respectively. Half of the preceding mean admits the
window at 2.5 Å. The two-sided rule rejects that window because the
tighter neck reduces the downstream mean. It chooses the neck at
4.21875 Å. All three station grids give those decisions.

| Rule | Matched window | Misplaced window | Unresolved |
| --- | ---: | ---: | ---: |
| Previous longitudinal rule | 18 | 0 | 6 |
| Half of preceding mean | 24 | 0 | 0 |
| 90% of smaller adjoining mean | 21 | 3 | 0 |

The counts include eight east arms on three grids. Both local rules
recover the mixed-profile window that had been withheld. A separate
factor analysis of the measured intervals gives a common range of
approximately **0.455–0.582** for the preceding comparison, including
the registered value of 0.5. With the smaller adjoining mean, even
the necessary factors are incompatible. Admitting the nearby window
requires a factor above 1.53. Skipping the first constriction inside
the moved-neck chamber requires a factor below 0.983.

## Independent geometry

The all-atom verifier confirms a four-window chamber and four open
paths at the 0.9375 Å probe. The chamber-window contact radius is
1.25 Å. The tight neck at 4.21875 Å has a contact radius of 1.015625 Å.
The exact check at the chamber window uses the shorter axial
neighborhood registered for these closely spaced necks.

The modified hull contains one four-mouth channel and four closed
cavities. The verifier assigns all 87 native local-region witnesses
to the same five components, with no cavity witness in the central box.
`Topography` registers the channel and its four `Mouth` children, plus
four `Void` features.

The result uses a supplied chamber center, an axial sleeve and one
probe radius. The [two-internal-neck study](../chamber_with_two_internal_necks/index.md)
tests the placement of that start and the effect of more than one
constriction inside the chamber. [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

[Compare the window decisions in Jupyter](inspect.ipynb).
{download}`Exact model <model_v1.json>` ·
{download}`Local area comparisons <predictions_v1.json.gz>` ·
{download}`Independent geometry and window scores <evaluation_v1.json.gz>`

Re-run both stages from the repository root.

```sh
python -m devtools.benchlab.chamber_local_support predictions.json.gz
python -m devtools.benchlab.chamber_local_support evaluation.json.gz --evaluate predictions.json.gz
```

```{toctree}
:hidden:

protocol
inspect
```
