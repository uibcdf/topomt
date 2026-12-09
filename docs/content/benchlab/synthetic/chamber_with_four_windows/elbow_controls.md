# A four-window chamber with a bent arm

If the graph gives a region equal votes for chamber and arm, how much
does the choice matter? We turned the east arm north and ran the
[registered experiment](elbow_protocol.md) at two bend positions. Both
outlets on the north face remain distinct. In both structures the
all-atom reference puts each undecided region wholly inside the chamber.

## The physical control

At a probe radius of **0.9375 Å**, a probe can travel from the center to
each exterior mouth, including around the elbow. The four inner windows
enclose **16.555093 Å³** of accessible space. Moving the bend changes five
occupied sites. Each changed atom center is at least 2.5 Å from the
central box and its expanded radius is 2.1875 Å. The accessible points
of the central chamber therefore coincide in the two open models.

| Probe radius (Å) | Whole structure, bend at 5 Å | Whole structure, bend at 7.5 Å | Inside the chamber, either bend |
| ---: | --- | --- | --- |
| 0.9375 | 1 component, 4 mouths | 1 component, 4 mouths | 1 component, 4 windows |
| 1.25 | 8 enclosed components | 9 enclosed components | 1 enclosed component, 6.139624 Å³ |
| 1.328125 | 8 enclosed components | 9 enclosed components | 1 enclosed component, 4.585216 Å³ |

The strict Python and Rust DFNs agree at all six cuts. At both larger
radii the graph follows the same central component that the independent
reference locates inside the sealed window planes.

## Which ties belong to the chamber?

First compare the number of graph steps to the central footprint and to
the competing supports. For a tie, subtract from its distance to each
mouth the fewest steps from the central footprint to that same mouth.
Sort the four offsets. The two policies below differ only when this profile is
equally close to the straight-arm chamber and arm examples.

| Bend position | Ties in the first step | Equal profile votes | Chamber volume missed by excluding equal votes (Å³) | Volume missed / excess when including equal votes (Å³) |
| --- | ---: | ---: | ---: | ---: |
| 5 Å from the center | 4 | 2 central | 0.072198 | 0 / 0 |
| 7.5 Å from the center | 2 | 2 central | 0.072198 | 0 / 0 |

In the nearer bend, two of the four initial ties lie wholly in the arms.
Including every initial tie would add **0.072198 Å³** outside the chamber.
The four relative distances reject both exterior regions. The raw
distances would admit one of them. In the farther bend there are no
exterior first-step ties. Each zero in the table has an upper bound of
zero. Nonzero volumes are rounded to six decimal places.

The four equal votes share **one profile**, the sorted offsets
`[-1, 3, 3, 5]`. Their tetrahedra touch the north central window in the
nearer bend and the south one in the farther bend. The same profile
occurred at the east window in the [straight long arm](neck_controls.md).
The experiment tests transfer across windows and arm layouts. Whether
an equal vote can also have exterior volume remains open, as does the
decision about an automatic chamber boundary.
[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

The [worked notebook](inspect_elbow.ipynb) draws both structures and
lets you inspect the distances, votes and physical volumes for each
region. To run it locally, place the four data files beside the notebook.
{download}`Notebook <inspect_elbow.ipynb>` · {download}`Input <elbow_input_v1.json>` · {download}`Graph predictions <elbow_predictions_v1.json.gz>` · {download}`Physical reference <elbow_reference_v1.json.gz>` · {download}`Scores <elbow_scores_v1.json>`

```{toctree}
:hidden:

elbow_protocol
inspect_elbow
```
