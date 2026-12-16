# How far into a dry bank does the probe body reach?

**15 December 2026 · [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180).**
Of 1,106 dry tetrahedra in two frozen passages, 100 receive positive
volume from the probe body. **38 of those 100 have no shore.** Conversely,
33 of the 95 tetrahedra with a shore receive zero. A shore locates an
interface between wet and dry carriers. The sphere can reach beyond
that interface, or fail to reach it at all.

## What we measured

Take the [groove and narrow tube](passage_banks.md) on their original
SciPy meshes with `shared_faces`, `positive_area` and a single finite
wet component $C$. A dry target $T$ excludes the center everywhere.
Measure the union over all allowed positions of that center inside
the hull. With $D$ the set of full-dimensional dry tetrahedra, the
[past-beach volume](strict_contact_contract.md#body-reach-and-contact) is

$$
V_D(C)=\sum_{T\in D}\mathrm{vol}\left(T\cap
\bigcup_{x\in C}B^\circ(x,p)\right).
$$

The sum counts each covered point once up to measure-zero boundaries.
It excludes any swept portion in a wet carrier and centers outside
the hull. A single probe placement need not fill the measured volume.
Keep parents separate on systems with disconnected center regions.

| Quantity | Surface groove, 2.2 Å | Narrow tube, 1.4 Å |
| --- | ---: | ---: |
| Dry tetrahedra | 704 | 402 |
| Geometric dry volume (Å³, rounded) | 3469.5 | 479.50149 |
| Reached / excluded / undecided | 44 / 660 / 0 | 56 / 346 / 0 |
| Total swept in dry cells (Å³) | [163.1402, 178.9738] | [39.8404, 43.5677] |
| In cells with a shore (Å³) | [116.9171, 126.4221] | [34.4105, 37.3724] |
| In cells without a shore (Å³) | [46.2230, 52.5517] | [5.4298, 6.1954] |
| Fraction missed by a shore-only sum | 26.77–31.01% | 12.68–15.26% |

All bounds are rounded outward. For contributions $A$ with a shore
and $B$ without one, bound $B/(A+B)$ by
$B_L/(A_U+B_L)$ and $B_U/(A_L+B_U)$ before rounding.
The comparison concerns all cells incident on a shore, regardless
of which source regions actually cover the shared polygon.

## Where are the reached cells?

The dry depth counts the minimum number of positive-area dry links
to a cell with a shore. It is a graph distance. The two probes differ
in size and each mesh has its own cell shapes and size distribution.

| Dry depth | Groove reached / total | Groove sweep (Å³) | Tube reached / total | Tube sweep (Å³) |
| --- | ---: | ---: | ---: | ---: |
| 0 | 21 / 37 | [116.9171, 126.4221] | 41 / 58 | [34.4105, 37.3724] |
| 1 | 18 / 80 | [43.0303, 48.4179] | 13 / 83 | [5.3310, 5.9959] |
| 2 | 4 / 125 | [3.1921, 4.1223] | 2 / 107 | [0.0987, 0.1995] |
| 3 | 1 / 138 | [0.00055, 0.01158] | 0 / 96 | [0, 0] |
| 4 and deeper | 0 / 324 | [0, 0] | 0 / 58 | [0, 0] |

The deepest reached groove cell has source atoms (37, 56, 57, 77).
The tube has two at depth 2, (51, 53, 59, 61) and (0, 6, 9, 17).
These are zero-based atom indices. Never turn the observed maximum
depth into a pruning rule. A thin tetrahedron may cost one graph
step while barely changing the physical distance.

### Three placements that can be checked by hand

The following decimal coordinates are exact in nm. For each pair,
the probe centered at $x$ covers the point $y$ strictly inside the
given dry tetrahedron. Distances are rounded in Å for comparison
with the radii above.

| Source atoms | $x$ in the wet component | $y$ in the dry cell | Distance (Å) |
| --- | --- | --- | ---: |
| 37, 56, 57, 77 | (−0.9578, 0.025, 0.375) | (−1.0165, 0.1416, 0.1997) | 2.18567 |
| 51, 53, 59, 61 | (−0.03511, −0.03967, 0.36592) | (−0.04962, −0.17797, 0.3778) | 1.39566 |
| 0, 6, 9, 17 | (−0.005745, −0.040527, −0.87194) | (0.067185, −0.158804, −0.883542) | 1.39438 |

The [placement tests](../../tests/test_passage_sweep.py) evaluate
all expanded balls and hull membership at $x$, locate its wet parent,
and test $y$ for inclusion in the target and exclusion as a center.
All four pyramids with the target faces as bases and $y$ as apex
have positive volume. The squared distance is strictly less than
$p^2$. A neighborhood of $y$ is therefore covered. The search used
the integration samples to propose placements. Verification uses only
the recorded inputs and positions, independently of the volume bounds.

## Checks, refinement and stopping

The [driver](../../devtools/benchlab/passage_sweep.py) binds the earlier
input, steric model and dry proof archive by digest. The [support check](../../devtools/benchlab/swept_component.py)
matches source quadruplets and bank membership, checks flat rows,
separates tetrahedral interiors and reconciles exact hull volume.
To prove dryness, replay each saved bisection and test every child
against the indicated expanded ball on the received coordinates.
Missing, extra or invalid proofs stop the run. The independent local
partition check remains available when no archive is supplied.
Verify every wet partition, anchor and declared join before selecting
all regions of the parent. The frozen component checks still own
global completeness of the center topology.

Use [the affine cut bounds](sweep_precision.md) at source depth zero.
The fixed outer enclosures include unsampled placements. Keep all
nearby sources, even when they come from distant carriers in the graph.
First test all targets at depth 3. Bounds of zero follow from box gaps
for 559 groove and 262 tube cells. Subsequent geometric tests at this
depth exclude a further 101 and 84. Positive reach requires a strictly
positive lower bound. A zero upper bound proves no strict reach since
any open ball meeting a full-dimensional closed tetrahedron would
cover some positive volume inside it.

Before the first aggregate measurement we chose the following
**full width** criterion for these two studies. In nm³ require

$$
U-L\le\min\left(0.01\sum_{T\in D}\mathrm{vol}(T),\
0.1L,\ \frac{4\pi_-}{3}p^3\right),
$$

using the lower bound from `_pi(32)`. This limits the uncertainty to
one percentage point of dry support, a tenth of guaranteed swept
volume and one probe volume. The relative swept limit controls both
cases. The [pilot](sweep_precision.md) has separate per-cell budgets.
Neither target establishes the accuracy of the independent center-volume
validator.

1. Refine the widest eligible cell one level at a time through depths
   6, 9 and 12. Break ties by mesh row. Intersect the new and previous
   intervals, rejecting a disjoint result. Update both endpoints of
   the sum and reevaluate the budget after every refinement.
2. Once the total succeeds, spend remaining steps on cells with
   $L_T=0<U_T$. This additional check resolves the **sign** of small
   contributions without requiring narrow relative bounds on each one.
   Keep a separate list of undecided rows if the depths or the shared
   250-step cap run out. Volume status alone cannot certify membership.

| Observation | Groove | Tube |
| --- | ---: | ---: |
| Initial interval (Å³) | [46.3721, 215.1087] | [6.4190, 57.6887] |
| Refinements for total / additional for signs | 78 / 4 | 98 / 3 |
| Distinct cells refined | 38 | 47 |
| Final width / permitted width (Å³, approximate) | 15.8335 / 16.3140 | 3.7273 / 3.9840 |

The initial pass left seven signs unresolved. One was settled while
tightening the total. All six others were positive, including the
depth-3 groove cell. The smallest proven lower bound among them,
on tube row 294, was about $3\times10^{-8}$ Å³. This establishes
strict reach on the received input. It does not establish a substantial
contribution or persistence under changes to the atomic radii.

## Evidence and replay

The [frozen record](../evidence/dfnd_passage_sweep_v1.json.gz) contains
the two model digests, coverage archive digests, probe in nm, wet parent,
dry volume, status, ordered refinement pairs (row, depth) and number
of steps spent on the aggregate. Each row contains the mesh index,
sorted source atoms, dry depth, candidate count after box filtering,
initial lower and upper bounds, then final lower and upper bounds.
All volume endpoints are rational strings in nm³. The [tests](../../tests/test_passage_sweep.py)
rebuild distances on the older face and seam links using the depth-zero
rows as seeds. They verify the totals, sign census and missed fractions.
Those checks read the archive. A fresh geometric calculation uses the
following code with one CPU and single-threaded numerical libraries.

```python
from pathlib import Path
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.passage_sweep import GROOVE, TUBE, _passage

saved = _read(
    Path('devguide/evidence/dfnd_passage_sweep_v1.json.gz'),
    'cec267848f37decfdc344ea9d4bdd4896a0febe2be2dccf244ba053ef0a2b3a0',
)
for case in (GROOVE, TUBE):
    assert _passage(case) == saved[case]
```

On Ixtlilton, Python 3.14, one low-priority CPU, preparation took about
30 and 75 seconds respectively. Separate runs with prepared targets
took about 61 and 130 seconds through the aggregate stopping point.
Each included the depth-3 survey. The final sign audit reused the
measured cell intervals and rechecked the two input identities. Peak
RSS across these phases stayed under 350 MiB. The staged runs contribute
to one study. They are not independent repeats or DFND runtime estimates.

The focused source selection passed 98 tests in 63.28 s. Two added
placement checks passed separately alongside the reporting and
comparative checks. Repository Ruff and formatting and bounded mypy
on the three changed Python files passed. Full CI, package and
platform qualification remain with the
[regular checkpoint](../forgejo_receiving_2026_11_20.md).

## Consequence for the next study

The [symbolic mesh replay](tetrarex_symbolic_replay.md) changed the
groove dry support even with the same physical opening. A cross-mesh
comparison needs fixed spatial targets. Start with the same interior
probe positions and fixed sections on both meshes. Compare lateral wall
coverage and local escape against the passage controls, then transfer
the tests to the paired cubic lattices. Keep the dry sum as supporting
evidence tied to one subdivision. Confinement and public atom roles
remain under review.
