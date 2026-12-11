# A chamber with tapering and a local neck

The [tapered-arm chamber](../chamber_with_tapered_arm/index.md) narrows
toward its east mouth. In this variant four wall atoms at 5 Å from
the center grow from 1.328125 to 1.484375 Å in radius. The channel
can then recover width near the next section before narrowing again
at the mouth. All 108 centers and atom IDs are preserved. The chamber
window stays at 2.5 Å.

The [registered comparison](protocol.md) uses the bounded areas of
the inferred constrictions and the mouth, together with the mean
areas of their intervening spans. A local span starts after the
position interval of one constriction and ends before the next. Its
mean area is the verified free volume divided by its length. This
separates the constriction measurements from their surrounding arm.

## Recovery and tapering give different profiles

The table shows the bounded areas at three constrictions and the east
mouth. Values are rounded for display. The sequence reads outward from
the center at a 0.9375 Å probe. The first constriction is the reference
chamber window in these three systems.

| East arm | First window (Å²) | Second constriction (Å²) | Third constriction (Å²) | Mouth (Å²) | Resolved changes |
| --- | ---: | ---: | ---: | ---: | --- |
| Separated necks | 0.413 | 0.413 | 0.101 | 0.413 | Comparable, down, up |
| Tapered arm | 0.413 | 0.229 | 0.101 | 0.026 | Down, down, down |
| Taper with a local neck | 0.413 | 0.026 | 0.101 | 0.026 | Down, up, down |

The tapered arm's first downstream span has a mean free area of
0.756 Å², compared with 0.276 Å² at the terminal span. Using the local
span recovers the window at 2.5 Å. In the separated-neck control the
mouth recovers the width seen before the distal constriction. The
area comparison with the final span recovers its window at 2.5 Å.
The original terminal stability check withheld both decisions.

In the reserved mixed profile, the span means decrease outward even
though the constriction areas recover between 5 and 7.5 Å. The
terminal mean alone selects 5 Å. The longitudinal rule retains the
recovery and the subsequent narrowing and withholds the chamber
decision. Separate bounds at constrictions and in their surrounding
spans are both useful in this geometry.

The mixed window's first downstream span has a mean area of about
0.491 Å², larger than the entire interval at the window. The moved-neck
control also has a larger first downstream mean, about 1.552 Å²,
although its first constriction is still inside the chamber. Using
the immediate span alone would therefore return an early boundary in
that control. This diagnostic leaves the registered rule unchanged.

## Window check

At the study probe, exact paths connect the center to all four
mouths. The independent verifier and the strict Python DFN agree on
one four-mouth hull component. The DFN has 57 local regions in that
component. The central box has four distinct windows. Independent
whole-plane coverage at contact gives maximum probe radii of 1.25,
1.015625, 1.09375 and 1.015625 Å along the four measured planes. This
confirms the narrowing, recovery and renewed narrowing independently
of the area comparison.

Across seven systems and three sampling grids, the longitudinal rule
matches the window in all 18 comparisons on the six original controls
and withholds all three decisions in the reserved case. The three
decisions in each system agree across the grids. The arm directions and the probe are
fixed. The rule still needs a criterion to assign a window in a mixed
profile. The [nearby tight-neck experiment](../chamber_with_nearby_tight_neck/index.md)
tests that decision with two local area references and a new geometry.
[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

[Inspect three kinds of longitudinal profile in Jupyter](inspect.ipynb).
{download}`Exact model <model_v1.json>` ·
{download}`Profile measurements <predictions_v1.json.gz>` ·
{download}`Independent geometry and window scores <evaluation_v1.json.gz>`

Re-run the profile and reference checks from the repository root.

```sh
python -m devtools.benchlab.chamber_longitudinal_profile predictions.json.gz
python -m devtools.benchlab.chamber_longitudinal_profile evaluation.json.gz --evaluate predictions.json.gz
```

```{toctree}
:hidden:

protocol
inspect
```
