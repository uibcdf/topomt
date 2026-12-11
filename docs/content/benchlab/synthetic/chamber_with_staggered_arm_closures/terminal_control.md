# What happens if only the terminal opening widens?

A probe can lose its route from the center to the ocean while
another probe still fits at the end of the arm. In the
[original sweep](span_history.md) this happened at a distal
restriction in the east arm. Could that observation distinguish
a distal restriction from a chamber window?

**The north window gives the same signal when its outer opening
is wider.** The distinction in the original experiment depended
on the geometry at the far end of the arm.

## Change four atoms at the far end

The north arm has an internal narrowing at 2.5 Å, a chamber window
at 5 Å and a terminal opening at 7.5 Å from the center. We reduced
four atomic radii around the terminal opening from 1.25 to 1.09375 Å.
At the initial probe of 0.9375 Å even the original expanded balls
end short of the chamber box. The registered chamber and the five
measurement boxes stay fixed. The [protocol](terminal_control_protocol.md)
specifies the intervention and the checks.

| North plane | Original closure bracket (Å) | Wider opening (Å) |
| --- | ---: | ---: |
| Internal narrowing | 1.30256–1.30260 | 1.30256–1.30260 |
| Chamber window | 1.24999–1.25003 | 1.24999–1.25003 |
| Terminal face | 1.24999–1.25003 | 1.40623–1.40627 |

The brackets enclose loss of the last strictly free point anywhere
on the corresponding transverse plane. They are rounded outwards.
The path test uses the full hull and includes off-axis routes.

At **1.26953125 Å**, the center has lost access to the north face
in both models. The outer north span still contains habitable space
in each. In the original geometry its 0.179095 Å³ is enclosed.
With the wider opening its 0.435168 Å³ reaches the ocean. The inner
north span stays attached to the center with 0.371674 Å³ in both.
The distal east restriction produces the same separation of the
center from an open outer span at the earlier sample of 1.1328125 Å.
Only the north cut is the registered chamber window.

## Follow the branches from large to small probes

[Explore the trees and volumes in Jupyter](inspect_terminal_control.ipynb).
To run the notebook locally, save these four files in the same folder.

{download}`Notebook <inspect_terminal_control.ipynb>` ·
{download}`Original spans <span_history_v1.json.gz>` ·
{download}`Trees and widened spans <terminal_trees_v1.json.gz>` ·
{download}`Independent checks <terminal_reference_v1.json.gz>`

```{figure} terminal_trees.png
:alt: Two bottom-up trees. E1 joins the center before N1 in both trees. The widened geometry adds a sealed N2 branch at the largest probe and an opening on N2 at the next four levels.

Read upwards as the probe shrinks. Each dot represents one connected
component inside the hull. A ring gives its number of exterior openings.
C follows the center. N1 and N2 mark successive north spans, E1 to E3
the east spans. Gray branches carry none of these labels. Rows are
equally spaced samples. Horizontal positions only separate branches.
```

A larger-probe component lies within one smaller-probe component.
We locate a witness to follow that inclusion. A join happens inside
the hull. Two components that reach the ocean can remain separate.
For example, follow the two rings at 1.1328 Å upwards to one
four-mouth component at 0.9375 Å.

| Probe decreases between samples (Å) | Branches joining the center | Marked spans on those branches |
| --- | ---: | --- |
| 1.337891 → 1.318359 | 1 | E1 |
| 1.318359 → 1.298828 | 1 | N1 |
| 1.269531 → 1.240234 | 5 | E2 and N2, plus three unmarked branches |
| 1.132813 → 0.937500 | 1 | E3 |

The same marked spans join in the same intervals in both models.
Several events in one interval may happen at different radii.
**E1 is outside the chamber and joins the center before N1, which
is inside.** Selecting the first ancestor of the center that includes
N1 would already include E1. The [fixed-witness argument](index.md#the-two-eastern-and-northern-cuts-impose-different-constraints)
also holds after the edit. At 1.318359375 Å the center reaches the
east witness at 3.75 Å, while the entire north plane at 2.5 Å is
blocked. Finer sampling cannot reverse that order for these witnesses.

## What changed in the tree?

The eight-level trees differ even when we ignore openings. At
1.5625 Å the wider geometry retains an additional **enclosed**
component. Within N2 it holds about 0.002139 Å³. The original N2
has no remaining free volume there. After observing this difference
we compared the other seven levels separately. The interior trees
then agree, including the unmarked branches, while the opening
counts on N2 still differ. This restricted comparison is exploratory.

The notebook also separates space already habitable on the incoming
branch from space gained as the probe shrinks. Between 1.26953125
and 1.240234375 Å the widened N2 brings 0.435168 Å³ of existing
space and gains 0.122658 Å³. These volumes refer to the fixed N2
box. The opening count, the amount of habitable space and the
interval of joining the center describe different properties.

## Independent checks and replay

The validator agreed with DFND on all five registered cuts and both
additional checks at 1.5625 Å. Across the seven checks it matched
31 components, 10 openings, 39 incoming links and 28 clipped-piece
witnesses. These totals count observations at different radii. The
remaining levels have native trees and local volume bounds. Full-hull
verification in this experiment covers the seven listed checks.

{download}`Original model <tight_model_v1.json>` ·
{download}`Four-atom edit <terminal_control_v1.json>`

```sh
python -m devtools.benchlab.terminal_control trees.json.gz
python -m devtools.benchlab.terminal_control checks.json.gz --reference trees.json.gz
```

The next question is which incoming branches belong to the chamber
at the open probe. A branch can describe an internal narrowing,
a chamber window or a more distant restriction. The tree constrains
the order in which they join. The [first-passage experiment](branch_attachment.md) tests
whether each branch favors the center or its next outward neighbor. [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

```{toctree}
:hidden:

terminal_control_protocol
inspect_terminal_control
branch_attachment
```
