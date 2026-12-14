# How far should we look on either side of a window?

Three [identical openings](window_shape.md) lie along an arm.
Where does the chamber end? Try standing in each opening and
comparing how much room you have in front of you and behind you.
In the original arm this works. In the extended chamber, narrowing
a **different** opening changes the answer.

[Explore the paired volumes in Jupyter](inspect_window_sides.ipynb).
Save the notebook and all three archives together for a local run.

{download}`Notebook <inspect_window_sides.ipynb>` ·
{download}`Paired volumes <window_sides_v1.json.gz>` ·
{download}`Checks and outcomes <window_side_checks_v1.json.gz>` ·
{download}`Earlier shapes <window_shape_v1.json.gz>`

## Two equal boxes

Take a free point in the opening. From there, follow the arm toward
the center and toward the mouth. On each side count the volume a
probe center can reach **without leaving that box**. Both boxes
are 2.5 Å across in each transverse direction. Their shared face
contains one connected opening. The probe radius is 0.9375 Å.

Call the inner and outer volumes $I$ and $O$. Use the [registered
contrast](window_sides_protocol.md)

$$
D = \frac{I-O}{I+O}.
$$

A positive value means more room toward the center. Choose the
largest positive contrast only when the bounds separate it from
every competitor. Require complete boxes at **all** candidate
planes. Start with one probe diameter on each side, or 1.875 Å.

For the original three openings at 2.5, 5 and 7.5 Å the contrasts
are **0.334, 0 and 0**. The first plane separates 3.959 Å³ on the
inside from 1.976 Å³ on the outside. At the other two planes the
opposing boxes have identical volumes. The first choice now has
a physical reason.

## When a distant throat changes the choice

Extend the chamber to 5 Å by moving two walls back from the passage.
Hold that window fixed and tighten the throat at 7.5 Å. Compare
the two leading candidates. Larger contrasts are in bold.

| Throat at 7.5 Å | Candidate (Å) | Inner (Å³) | Outer (Å³) | Contrast |
| --- | ---: | ---: | ---: | ---: |
| Original | 2.5 | 6.440 | 3.543 | **0.290** |
| Original | 5 | 2.755 | 1.976 | 0.165 |
| Tightened | 2.5 | 6.440 | 3.543 | 0.290 |
| Tightened | 5 | 2.755 | 1.427 | **0.318** |

Only one of these four boxes changes. The outer box at 5 Å extends
to 6.875 Å. The atoms around the throat at 7.5 Å exclude probe
centers inside that box. Enlarging those atoms removes about
0.550 Å³. The window at 5 Å now wins. **The correct choice in the
second model depends on the downstream throat.**

The reserved combination also enlarges one wall atom at the 5 Å
window. The contrast still selects 5 Å at one diameter. The
independent validator confirms a connected chamber with four windows
in the specified box and one component with four exterior openings
in the hull. The 61 local DFN regions give one channel with four
mouths in `Topography`. The validator checks whether a proposed cut
has the required connections. It leaves the choice among
[admissible cuts](fixed_sections.md#how-much-does-the-reference-tell-us)
open.

## Does the answer survive a change of scale?

```{figure} window_sides.png
:width: 665px
:alt: At two radii the extended chamber returns 2.5 Å and the same chamber with a tight throat returns 5 Å. At shorter lengths both return 2.5 Å. The uniform tube has no selection.

Each column gives the **length of each box** in probe radii.
The entries give **window positions** in Å. Green cells match
the design in the right column. Orange cells pick a different
plane. Gray cells have no decision. Each arm appears once here,
with the tighter chamber shown on its original mesh.
```

The [four buried sites](branch_mesh.md) each give two more observations
of the same chamber. All five meshes agree on both arms at every
length. The 25 observations below include those eight repeats.
The uniform tube is a separate negative control. At every length
its contrast bounds include zero at every plane and the rule abstains.

| Length per side | Match | Different plane | Undecided | Box too long |
| --- | ---: | ---: | ---: | ---: |
| 0.9375 Å | 2 | 5 | 18 | 0 |
| 1.40625 Å | 5 | 19 | 0 | 1 |
| 1.875 Å | 16 | 8 | 0 | 1 |

Counting the repeated chamber only once leaves **12 matches, four
different choices and one incomplete arm** at the primary length.
The systems share construction details. These are observations on
the controls, with no estimate of predictive accuracy elsewhere.

Of the 24 observations measurable at a diameter, shortening the boxes
to 1.5 radii preserves 13 choices and reverses 11. At one radius
four agree, two reverse and 18 become undecided. Only four choices
persist at all three lengths. Three of those select internal necks
in the extended chamber, the chamber with two internal necks and the
wider north arm. Only the displaced west window matches throughout.

## What do shape and volume tell us together?

We compared the 21 shared observations after scoring. In **all eight**
where shape gave a unique choice, the two criteria disagree. Shape
recovers the design in seven, volume in one. These include five
measurements of the tighter north arm. Counting it once leaves
three matches for shape and one for volume among the disagreements
with a unique shape choice. The other thirteen shape decisions
used a tie convention. Both methods match in eleven of those.

Shape describes the opening. The contrast measures how much the
accessible volume changes across it over a stated distance. The
measurements are useful separately. Neither establishes a unique
chamber boundary in these controls.

Next, [measure the part of the chamber that the cuts share](cut_membership.md)
and the volume each arm gains or loses as its window moves.

## Reproduce the study

The calculation checked 205 complete pairs of boxes. Two pairs
would extend past the short arm's mouth. Each connected volume has
an absolute interval width of at most $10^{-6}$ Å³. The notebook
recomputes the contrasts from the saved bounds. The first command
below regenerates the measurements. The second checks the reserved
model and scores the **frozen** measurements in the checkout.

```sh
python -m devtools.benchlab.window_sides measured.json.gz
python -m devtools.benchlab.window_side_evaluation checked.json.gz
python -m pytest -q tests/test_window_sides.py tests/test_window_side_evaluation.py
```

```{toctree}
:hidden:

window_sides_protocol
inspect_window_sides
cut_membership
```
