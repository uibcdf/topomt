# A blind branch just outside the east window

A vacancy at `(5, 2.5, 0) Å` creates space beside the east arm, one
lattice step beyond the central window. The
[registered experiment](blind_flank_protocol.md) tests its attachment
and checks the resulting DFN against the straight arm.

## The branch changes the open graph

At a probe radius of 0.9375 Å the independent all-atom reference certifies
one free lateral path from the east arm to the vacancy. The branch box
contains one connected region of **1.289299 Å³** with a single permeable
patch toward the arm. The entire edit adds **3.257946 Å³** outside the
chamber. The four outside mouths and four central windows remain
distinct, and the open chamber keeps its original **16.555093 Å³**.

| Open graph at 0.9375 Å | Straight arm | With the blind branch |
| --- | ---: | ---: |
| Accessible regions | 57 | 61 |
| Pairs of adjacent regions | 84 | 88 |
| Exterior mouths | 4 | 4 |

Matching tetrahedra by source atoms identifies seven new accessible
carriers beyond the east window and twelve new adjacency pairs with both
ends on that side. Some changes in carrier identity arise from the new
tessellation. The independent branch certificate establishes the
physical change. Both the attachment and the blind end map to open DFN
regions carried by tetrahedra east of the window.

At 1.25 and 1.328125 Å the full hull has seven sealed components. The
central box contains one sealed component at each of these radii. Python
and Rust agree, and the graph lineage identifies that central component
at both cuts.

## The equal votes remain inside

| Relative mouth-distance policy | Chamber volume missed (Å³) | Exterior volume included (Å³) |
| --- | ---: | ---: |
| Exclude equal votes | 0.072198 | 0 |
| Include equal votes | 0 | 0 |

Regions 4 and 6 repeat the straight arm's `[-1, 3, 3, 5]` profile and lie
entirely inside the chamber. Region 36 also ties on initial hop distance.
Its relative profile `[0, 3, 4, 5]` gives it a strict arm vote and the
reference puts all its 0.036099 Å³ outside the chamber. The regions
incident to the branch attachment and tip are distinct from these three
ties. Each reported zero excess has a certified upper bound of zero.

The graph changes near the window and the equal votes keep the same
profile and physical location. An exterior equal vote remains an open
possibility. [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

## Inspect the result

The [worked notebook](inspect_blind_flank.ipynb) reads the independent
branch volume, the graph comparison and the bounds for both tie policies.
Save the four data files beside it to run it locally.
{download}`Notebook <inspect_blind_flank.ipynb>` · {download}`Input <blind_flank_input_v1.json>` · {download}`Predictions <blind_flank_predictions_v1.json.gz>` · {download}`Physical reference <blind_flank_reference_v1.json.gz>` · {download}`Scores <blind_flank_scores_v1.json>`

```{toctree}
:hidden:

blind_flank_protocol
inspect_blind_flank
```
