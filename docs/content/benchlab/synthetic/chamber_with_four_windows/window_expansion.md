# A wider arm just outside a chamber window

We changed the width of the east arm at 5 Å from the chamber center, one
lattice step beyond its window. In the first model we reduced the radius of
one atom on the flank. In the second we also reduced the radius of the
matching atom on the other side. The 0.9375 Å probe tests the open passage.
The 1.25 Å and 1.328125 Å probes test the sealed chamber. The
[registered protocol](window_expansion_protocol.md) fixes the
calibration, probe radii and two tie policies before any computation.

## Extra space in the arm, the same open graph

| Treatment | Added arm volume at 0.9375 Å (Å³) | Missed chamber volume with equal votes excluded (Å³) | Missed / excess volume with equal votes included (Å³) |
| --- | ---: | ---: | ---: |
| Widen one flank | 1.580297 | 0.072198 | 0 / 0 |
| Widen both flanks | 3.160594 | 0.072198 | 0 / 0 |

The expanded atoms that changed all miss the central box. Its accessible
set therefore stays identical to the original long arm's at the open
probe, with a volume of **16.555093 Å³**. The new lateral segments connect
previously obstructed positions to the open east arm. In each treatment
the independent checker finds one connected hull interior, the same four
exterior mouths and four separate windows across the central box.

Python and Rust produce the same predictions in both treatments.
Matching by source atoms, the open unweighted graph has the same nodes,
adjacencies and mouth incidence as the original long arm. The additional
volume lies in existing graph support. At 1.25 and 1.328125 Å, the
whole-hull counts are seven and eight enclosed components. DFND selects
the same single central component located by the independent checker at
each closed cut.

## What the equal votes add

In both treatments regions 4 and 6 have the same relative profile,
`[-1, 3, 3, 5]`. Their volumes lie wholly inside the chamber and
together account for 0.072198 Å³. Region 37 also ties initially, but its
relative profile `[0, 3, 4, 5]` gives it a strict arm vote. Its 0.036099 Å³
lie wholly outside. That region would be included by counting every
initial hop tie. The reported zero errors have exactly zero upper bounds.

This control establishes stability under a local change in accessible
volume that preserves unweighted connectivity. It repeats the original
long arm's equal votes. A geometry with a new exterior region or
adjacency near a window would test whether an exterior region can
receive an equal profile vote. [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

## Inspect the experiment

The [worked notebook](inspect_window_expansion.ipynb) reads the saved graph
votes and independent volume bounds. Save the four data files beside it to
run it locally.
{download}`Notebook <inspect_window_expansion.ipynb>` · {download}`Input <window_expansion_input_v1.json>` · {download}`Graph predictions <window_expansion_predictions_v1.json.gz>` · {download}`Physical reference <window_expansion_reference_v1.json.gz>` · {download}`Scores <window_expansion_scores_v1.json>`

```{toctree}
:hidden:

window_expansion_protocol
inspect_window_expansion
```
