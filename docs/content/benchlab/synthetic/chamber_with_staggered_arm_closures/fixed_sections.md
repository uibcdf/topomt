# Where should the walk stop?

A probe in the east arm heads toward the chamber. It crosses a plane
2.5 Å from the center, turns back and reaches the next span of the arm.
Should we count it as going inward or outward? **Both observations
matter.** One records where the probe went first. The other records
which target it eventually reached first.

[Explore the paired walks in Jupyter](inspect_fixed_sections.ipynb).
For a local run save these two files together.

{download}`Notebook <inspect_fixed_sections.ipynb>` ·
{download}`Paired probabilities <fixed_sections_v1.json.gz>`

## Two observations on the same path

Use the [five triangulations](branch_mesh.md) of one chamber.
A small sphere buried inside another sphere changes the mesh while
leaving the space accessible to the probe unchanged. The first span
of each arm lies between a **near plane** at 2.5 Å and a **far plane**
at 5 Å. Both distances are measured from the center along that arm.

1. Record which plane the walker crosses first. All wet tetrahedra
   in this example lie on one side of each plane, so no node needs
   to be split at a plane.
2. Continue on the same graph until the walker first reaches the
   [central footprint or the second span's footprint](branch_measures.md),
   or escapes to the ocean. The footprints can change with the mesh.
   Here a target always wins before escape.

The walk uses the open probe of 0.9375 Å. The figure starts walkers
uniformly in the volume accessible to the larger probe of
1.337890625 Å in the first box. Each next crossing is chosen in
proportion to the area free to the open probe center.

```{figure} fixed_sections.png
:alt: On the east arm the first crossing and later target favor opposite sides for the east inner and north inner edits. On the north arm both observations favor the center throughout.

Each row follows one preparation. The circle gives the percentage
crossing the near plane first. The diamond gives the percentage
reaching the central footprint first. The dashed line marks 50%.
The row label identifies where the buried sphere was added.
```

## How a return changes the answer

For every 100 walkers in the east arm on the **north inner** mesh,
about 57 first cross toward the center. About 7.5 of the original
100 cross that way but ultimately reach the outer target first.
None follow the opposite sequence. The center's share drops just
below half. These are expected fractions from a probability calculation.

| Buried site | Near first | Subtract near then outer | Add far then center | Center first |
| --- | ---: | ---: | ---: | ---: |
| None | 62.62% | 3.70% | 3.68% | 62.60% |
| East, inner | 47.45% | 4.83% | 8.41% | 51.04% |
| East, outer | 69.99% | 6.86% | 0.90% | 64.03% |
| North, inner | 57.25% | 7.50% | 0.00% | 49.75% |
| North, outer | 66.99% | 0.00% | 6.41% | 73.40% |

Columns are rounded separately. Each path contributes once, even
if it crosses the same plane several times. On the original mesh
the two percentages differ by only 0.02 percentage points, yet about
7.38% of paths reach the opposite target. Returns in the two
directions almost cancel.

Holding the planes fixed removes the reversal between the **north**
edits for this area walk. Between the **east** edits the near-first
probability still changes from 47.45% to 69.99%. With starts uniform
in the open volume it changes from 47.03% to 69.88%. The moving
targets explain only part of the sensitivity.

## When does area weighting help?

Look at the **north arm** on the original mesh and the two east edits.
The same six wet regions and their internal crossings remain between
the planes. Each of two regions at the near plane has two passages
through it on the original mesh and one after either edit.
The total free area per source region is preserved within the bounds.

| Mesh | Near passages | Near area (Å²) | Near first by count | Near first by area |
| --- | ---: | ---: | ---: | ---: |
| Original | 4 | 0.99008 | 67.57% | 74.70% |
| Either east edit | 2 | 0.99008 | 58.56% | 74.70% |

When the walk stops at that plane, the separate passages from a
given region have the same outcome. Adding their areas preserves
the transition weight to that outcome. Counting them gives the
subdivision itself a vote. When the interior regions change, the
walker also encounters a different sequence of choices. Treating
the whole span as one well-mixed state would give 61.40% in the
east and 70.63% in the north from the two exit areas alone.

## Does this locate a chamber window?

The [registered test](fixed_sections_protocol.md) asks whether both
original preparations favor the same side. The second preparation
starts uniformly over the nodes receiving larger-probe volume.
A tie or disagreement leaves the span undecided. The authored
window puts the first east span outside and the first north span
inside the chamber.

| Arm | Crossing weight | Correct | Wrong | Undecided |
| --- | --- | ---: | ---: | ---: |
| East | Count | 2 | 2 | 1 |
| East | Free area | 1 | 4 | 0 |
| North | Count | 4 | 1 | 0 |
| North | Free area | 5 | 0 | 0 |

A window marks where a chamber meets an arm. A throat describes
a local narrowing along a passage. The [least-area cut](branch_measures.md)
and the first crossing answer different questions. Neither rule
locates both windows across the five meshes. These observations
describe one synthetic geometry and a discrete walk. They supply
neither a transport time nor a new feature in `Topography`.

## How much does the reference tell us?

The [construction](protocol.md) keeps the east window at 2.5 Å.
It adds a layer to the north arm and designates the former hull
plane at 5 Å as the north window. The tighter variant increases
the radii of two atoms at the **inner** north section. It keeps
the window labels fixed.

We revisited the [earlier spatial partitions](local_windows.md)
after scoring. Hold the west and south planes at 2.5 Å. For east
and north allow either 2.5 or 5 Å, independently. That gives four
different chamber interiors. Each has a connected center and four
separate arms, each leading to its own exterior mouth.

| First spans included in the chamber | Passes the wider model's local tests | Passes the tighter model's local tests |
| --- | --- | --- |
| Neither | No | Yes |
| North only, as constructed | Yes | Yes |
| East only | No | Yes |
| Both | Yes | Yes |

The local tests check separation, remaining free volume and the
change in mean area before ranking the alternatives. They leave
all four interpretations available in the tighter model. The
scores above measure recovery of the construction. A different
assignment can still preserve all physical connections.

Next, [compare the shapes of the openings](window_shape.md) when
the chamber grows and when a throat tightens farther down the arm.

## Reproduce and check

For each possible first landing beyond a plane we multiply its
probability by the probability of reaching each target from there.
We check both totals against direct solutions. A separate calculation
propagates probability one crossing at a time, remembering the first
plane. All 170 node and weight combinations agree within the
bounds, with less than $10^{-8}$ probability left unallocated in
each propagation. Both calculations use the same strict graph and
area measurements.

From the checkout, use one worker and a disposable output path.

```sh
python -m devtools.benchlab.fixed_sections paired.json.gz
python -m pytest -q tests/test_fixed_sections.py tests/test_fixed_section_controls.py tests/test_local_chamber_windows.py
```

```{toctree}
:hidden:

fixed_sections_protocol
inspect_fixed_sections
window_shape
```
