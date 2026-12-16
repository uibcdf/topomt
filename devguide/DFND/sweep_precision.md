# How much volume can the probe occupy beyond a shore?

**15 December 2026 · [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180).**
In one dry tetrahedron of the surface groove the body of a 2.2 Å
probe can cover between 7.59247 and 7.78481 Å³ of the available
13.5 Å³ of geometric support. Its center cannot enter that tetrahedron.
The [narrow tube](../../docs/content/benchlab/synthetic/straight_tube_narrow_dense/index.md)
provides a second example on a much smaller support. The fractions
refer to the union of all placements in one wet component. A single
placement need not cover the entire union.

## Which supports and how precise?

Use the [frozen passage inputs](../../devtools/benchlab/passage_banks.py)
and the [two previously measured shores](swept_union.md#two-measured-interfaces-and-their-dry-neighbors).
Keep the exact received coordinates, radii, probe and mesh in nm.
Select `shared_faces`, `positive_area` and one Python worker.
For each passage take the previous positive target and the dry cell
at greatest finite wet depth, breaking ties by smallest mesh row.
The depth proposes a negative control. Geometry must still prove zero.

| Input and probe | Shore | Dry row | Source atoms, zero-based | Geometric volume (Å³) | Body sweep (Å³) |
| --- | ---: | ---: | --- | ---: | ---: |
| Groove 2.2 Å | 3 | 148 | 109, 111, 113, 127 | 13.5 | [7.592473, 7.784804] |
| Groove 2.2 Å | — | 550 | 212, 214, 238, 239 | 4.5 | [0, 0] |
| Tube 1.4 Å | 1 | 2 | 0, 1, 6, 8 | 0.320847 | [0.048564, 0.049346] |
| Tube 1.4 Å | — | 35 | 7, 34, 35, 79 | 0.599927 | [0, 0] |

Values for geometric volume are rounded. Bounds on the sweep are
rounded outward. Before integration, require a full interval width
$U-L\le\min(0.5\ \mathrm{Å}^3, V_T/20, L/10)$ where $V_T$ is the
tetrahedron volume. This limits absolute error, separates changes of
five percentage points of a cell and protects small contributions from
a loose absolute budget. If $L=0$, only $U=0$ passes. Compare rational
bounds before rounding. These are pilot targets. The
[independent center-volume qualification](physical_reference_validator_plan.md)
uses its own tolerances for a different quantity.

The [replay](../../devtools/benchlab/sweep_precision.py) checks the
selected cell rows, local atom maps, dry membership and lack of free
centers. It verifies the declared wet regions and their joins. It
retains every nearby enclosure of the one component, including remote
carriers. For both negative targets an exact box gap of at least $p$
eliminates every candidate before subdivision. At zero probe radius
the groove target admits one free region and the tube target none.
In the latter, the bare atoms cover the cell, which independently
excludes the body by the triangle inequality. The dry depth alone
proves neither result.

## Using part of a boundary tetrahedron

The [original partition](swept_union.md#partition-the-target-once)
already proves full coverage or exclusion on many target simplices.
At the depth limit it counts each undecided leaf of volume $v$ as
$[0,v]$. Keep precisely the same leaves. On each undecided one use
two affine fields to bound the fraction swept. Work in the same
integer lattice. The inner radius $r_-$ is contracted by two units
and the outer radius $r_+$ is enlarged by two to enclose the rounding
of source coordinates. All target vertices and bisections are exact.

**Sufficient for coverage.** Choose a single admissible pose $z$ near
the centroid from the retained inner samples. For vertices $v_j$ set
$u_j=\|v_j-z\|^2-r_-^2$. By convexity, at $x=\sum_j\lambda_j v_j$ the
squared distance minus $r_-^2$ is at most $\sum_j\lambda_j u_j$.
A negative interpolant proves coverage. Different nearest poses at
each vertex could give a false lower bound. Four disjoint balls
centered at the corners of a regular tetrahedron demonstrate the risk.
Without any sampled pose the lower fraction is zero.

**Necessary for coverage.** For each surviving outer enclosure $E$,
use any integer direction $d_E$ and $h_E=\max_{z\in E}d_E\cdot z$.
The maximum is attained on the stored vertices. For any $z\in E$,

$$
\|x-z\|^2-r_+^2 \ge
2d_E\cdot x - 2h_E - \|d_E\|^2 - r_+^2 = g_E(x).
$$

This follows by expanding $\|x-z-d_E\|^2\ge0$. A short search toward
the nearest point of the enclosure improves the direction. Its accuracy
affects tightness only. Take $l_j=\min_E g_E(v_j)$. For **every** $E$,
$\sum_j\lambda_j l_j\le g_E(x)$. Thus coverage requires a negative
interpolant even when the nearest source changes within the leaf.
Use all surviving children when a source is subdivided. The outer
test covers the union once.

**Fraction cut by a plane.** With one negative and three nonnegative
values the retained tetrahedron has volume fraction equal to the product
of the three edge crossing parameters measured from the negative vertex.
With one nonnegative vertex subtract the opposite tetrahedron. For
values $-a,-b,c,d$ with $a,b>0$ and $c,d\ge0$, set
$t_{ac}=a/(a+c)$ and likewise for the other three pairs. Triangulation
of the cut prism gives

$$
t_{ac}t_{ad}+(1-t_{ac})t_{bc}t_{ad}+(1-t_{ad})t_{bc}t_{bd}.
$$

An identically zero interpolant has zero strictly negative fraction.
Compute both fractions as rationals, round outward on a 48-bit dyadic
grid, multiply by the exact leaf volume and sum over disjoint leaves.
For a fixed subdivision this can only tighten or preserve the old
interval. Different refinements need not give nested bounds. Require
overlap and keep any exhausted budget visible.

## Where does refinement pay?

Source depth $s$ splits possible center sets. Target depth $d$ bisects
the dry tetrahedron. Each row uses a single traversal for both widths.
Widths are approximate in Å³. Times in seconds include integration
and both estimates, with source trees already prepared.

| System | $s$ | $d$ | Whole-leaf width | Cut width | Status with cuts | Seconds |
| --- | ---: | ---: | ---: | ---: | --- | ---: |
| Groove | 0 | 9 | 5.405273 | 0.672974 | unresolved | 0.84 |
| Groove | 2 | 9 | 5.352539 | 0.519228 | unresolved | 3.05 |
| Groove | 0 | 12 | 2.801514 | 0.366147 | met | 2.08 |
| Groove | 2 | 12 | 2.653198 | 0.192330 | met | 6.69 |
| Tube | 0 | 9 | 0.060785 | 0.002862 | met | 0.73 |
| Tube | 2 | 9 | 0.060785 | 0.002800 | met | 2.29 |
| Tube | 0 | 12 | 0.026789 | 0.000826 | met | 1.95 |
| Tube | 2 | 12 | 0.026789 | 0.000781 | met | 5.42 |

At $s=2,d=12$ the widths fall by factors of 13.8 and 34.3 relative
to counting unresolved leaves whole. These factors concern precision.
Both targets benefited more from increasing $d$ from 9 to 12 than from
increasing $s$ from 0 to 2 at depth 9. The source refinement helps
more in the groove. It provides no general estimate of the independent
errors. All four intervals on each target overlap. The final bounds
also lie within the earlier whole-leaf intervals at depth 15.

### Cost and repeatability

On Ixtlilton in `MolI_dev@3.14` one low-priority CPU prepared the two
groove targets in 29.10 s and the two tube targets in 76.77 s.
The four measurements and two zero checks per system brought elapsed
time including startup to 43.86 and 89.26 s, with peaks of 321260 and
338468 KiB RSS. Skip splitting a source root whose box is at least
$p$ away from **every** requested target box. The same gap later
rejects the root. Before this filter, preparation took 32.70 and
142.86 s respectively. The common measurements matched to ten decimals
in Å³. These single observations include variable machine load.

The [controls](../../tests/test_sweep_precision.py) exercise the
sphere, two-ball lens union, capsule, four corner sectors, spherical
octant, tangency, affine cuts through vertices and a dry target reached
only across an edge. On [the complete six-atom control](sweep_refinement.md#a-body-can-reach-past-an-edge)
at $s=1,d=9$, the old total was [0.168457, 0.527344] nm³ and the cut
total [0.350112, 0.386934] nm³. At $s=1,d=12$ the cut total was
[0.371289, 0.380797] nm³. The latter contains a contribution between
0.067475 and 0.069626 nm³ from the cell without a shore. These totals
meet the previous 0.1 nm³ control budget, which is distinct from the
passage targets above.

Run `python -m pytest -q tests/test_sweep_precision.py`. To repeat one
passage, use the checkout on a single CPU and choose `GROOVE` or `TUBE`.

```python
from dataclasses import replace
from devtools.benchlab.sweep_precision import GROOVE, TUBE, _assess, _cut_volume, _passage

p, (reached, control) = _passage(GROOVE, source_depth=2)
for target in (control, reached):
    seen = []
    for d in ((0,) if target is control else (9, 12)):
        for s in (0, 2):
            sources = target['sources']
            if s == 0:
                sources = [replace(c, children=()) for c in sources]
            row = _cut_volume(target['vertices'], p, sources, d)
            a, b = row['whole'], row['cut']
            assert a.lower <= b.lower <= b.upper <= a.upper
            assert all(b.lower <= old.upper and old.lower <= b.upper for old in seen)
            seen.append(b)
            assert b.upper == 0 if target is control else b.lower > 0
            check = _assess(b, target['cell_nm3'])
            print(target['tid'], s, d, check['status'],
                  *(float(1000*x) for x in (a.lower, a.upper, b.lower, b.upper)))
```

## Verification scope

All 15 precision tests passed. The wider serial Python 3.14 selection
included the graph, contacts, passage walls, sweeps, reader examples,
attribution and reporting. It passed 251 tests in 158.80 s with peak
RSS 504264 KiB. The missing end-to-end `nonresident_passage` example
remains skipped and the geometry snapshot test emitted a NumPy shape
deprecation warning. Repository Ruff and formatting passed. Bounded
mypy with `--check-untyped-defs --follow-imports=skip --ignore-missing-imports`
passed on the three sweep modules and the new tests. The
[edge report](../archive/dfnd_edge_identity.md#verification-scope)
records the separate graph typing baseline. This local source check
used one worker with JIT disabled. Full CI and installed qualification
remain at the [regular checkpoint](../forgejo_receiving_2026_11_20.md).

## Next decision

These selected supports cannot establish whole-passage totals. For
the 704 groove and 402 tube dry cells, first audit the complete support,
count exact exclusions and rank the remaining contributions by interval
width. Keep cells with no shore. Set the budget on the sum and refine
the largest remaining uncertainties first. Check the two source levels
when progress from target cuts slows. Preserve separate parents on split
systems. Transfer to the public catalogue remains under review.
