# How far can we tilt a section and still reach the window?

**16 December 2026 · [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180)
· [Protocol](u_tilt_protocol.md) · [Measurements](../evidence/dfnd_u_tilt_v1.json.gz)**

A probe of radius 1.4 Å starts in the left arm of the [U-shaped
passage](u_sections.md) at a height of 5.5 Å. A horizontal cut
misses the window in the opposite arm. Tilt the cut upwards by
3.58° and the probe can travel straight to the window. At 14.04°
the cut still meets the window, but a wall now blocks every
in-plane path to it.

**Both secant scales from the [120° bend](bend_sections.md) miss
this opportunity.** At this station their tilts are 18.20° and
30.05°. The open interval lies between the horizontal plane and
the first of those two tilts. All three sampled planes miss it.

![Three cuts through a point in the left arm. The lower lip blocks the horizontal cut, a small upward tilt clears both rows, and a steeper cut hits the central row.](../evidence/dfnd_u_tilt_v1.png)

The left panel shows the traces of the planes through the center of
the U. Gray disks exclude the probe center. The two curves on the
right measure the perpendicular gap from the line to the projected
disks, positive for clearance. A full-width barrier rules out a
detour around a blocked line in this particular geometry.

## What the station sees

Use the same 100 atoms, atomic center hull and five prescribed
segments as the previous window study. The path runs from the
left upper mouth (MOU-1) to the right upper mouth (MOU-2). The
window (MOU-3) is lateral **for this path**. All three openings
remain assigned to CHA-1. The words terminal and lateral describe
an opening relative to a chosen route.

The path length $L$ is 23.29706 Å. At each height on each arm we
hold the station fixed. We use a horizontal plane and planes
perpendicular to the secants with arc half-spans $L/16$ and $L/8$
(1.456 and 2.912 Å). Clip the secant endpoints at the ends of the
path. Near a bevel a secant can span more than one segment.

| Height (Å) | Arm | Horizontal | $L/16$ | $L/8$ |
| ---: | --- | --- | --- | --- |
| 5.1 | Left | — | — | Right terminal blocked |
| 5.1 | Right | — | — | Left terminal blocked |
| 5.5 | Both | — | — | — |
| 6 | Left | Window reached | Window blocked | — |
| 6 | Right | Window reached | — | — |
| 7.5 | Left | Window blocked | Window blocked | Window blocked |
| 7.5 | Right | Window reached | Window reached | Window reached |
| 9.5 | Both | — | — | — |
| 11.9 | Both | — | — | — |

A dash means that the plane misses every opening. **Blocked** means
that the plane intersects the named opening in a different connected
free piece from the station. **Reached** admits any continuous path
within the section. Rows marked both summarize two station tests.

* The two secants agree on the reachable outlets at all 12 stations.
  At 6 Å the horizontal cut allows access from both arms. Both
  secant scales exclude it. In the left arm the shorter secant still intersects the
  window. Recording only intersection would give the wrong answer.
* At 5.1 Å the longer secant meets the opposite terminal across a
  barrier. As a separate positive control at 11.9 Å we increased
  the half-span to $L/3$ so that it crossed a distant turn. The
  resulting plane tilted by 5.46° and each station reached its own
  terminal. Neither result supplies a new lateral opening.
* The 36 routine trials, two terminal controls and six extra slope
  checks use **28 distinct planes**. Of these, 26 cut the route twice
  and two cut it once. No segment lies in a cut. Each station retains
  its own answer even where the plane is shared.

## An independent angular prediction

Use Å in this derivation and the received binary64 values in nm for
verification. Every plane in the following family contains the $y$
direction and passes through $p=(-4.5,0,5.5)$. Its trace at $y=0$ is

$$
z=5.5+m(x+4.5),\qquad 0\le m\le 1/4.
$$

The target is on the right face at $x=9$. The straight segment to
that face sweeps a subset of the rectangle $-4.5\le x\le 9$,
$5.5\le z\le 8.875$. The [geometric reference](../../devtools/benchlab/u_tilt_reference.py)
bounds the distance of every expanded sphere from this rectangle.
Only two pairs can obstruct a segment. Their projected centers are
$(9,3)$ at the lower lip and $(0,9)$ in the central row. Both pairs
lie at $y=\pm a$ with $a=1.5$ Å. Their disk radius in the central
slice is $h=\sqrt{3.28^2-a^2}$ Å.

The perpendicular feet from both centers lie on the segment throughout
the slope range. For access the probe must clear both projected disks.

$$
\frac{2.5+13.5m}{\sqrt{1+m^2}}>h,\qquad
\frac{3.5-4.5m}{\sqrt{1+m^2}}>h.
$$

Why do these two tests suffice for paths that can leave $y=0$?
If the segment is blocked at some $x$, the inner pair covers at
least $[-2a,2a]$ in $y$ there. The two complete outer grids cover
the rest of the width. The squared distance to an outer site is
bounded by the sum of the squared half-spacings in $x$ and $z$ and
the squared gap from $2a$ to the outer face. The reference checks
these bounds on the actual grid. Any path to the right face must
cross this $x$ at the same height within this plane. If both tests
pass, the segment at $y=0$ itself certifies access.

The left expression increases with slope and the right one decreases.
Rational bisection on their squares brackets each root to within
$2^{-42}$ in slope. Contact blocks passage. The following values
are rounded for display.

| Limiting row | Slope | Tilt (degrees) | Ideal secant half-span (Å) |
| --- | ---: | ---: | ---: |
| Lower lip | 0.030986385 | 1.774821 | 0.437892 |
| Central row | 0.124564661 | 7.100456 | 0.601536 |

Access holds strictly between the two roots in this family. To derive
the last column let $b=0.4$ Å be the arc distance to the bevel. For a
half-span $s$ placing one endpoint on that bevel and the other on the
vertical arm, let $d=(s-b)/\sqrt{2}$. The secant sets the transverse
slope $m=d/(s+b+d)$. The inverse is $s=b(1+t)/(1-t)$ with
$t=\sqrt{2}m/(1-m)$. Both bounds fall inside that bevel regime.
This continuous conversion describes ideal secants. The paired trials
use the [rounded normals](transverse_apertures.md#construction-and-measures)
of the earlier study.

The plane first intersects the window just above 1.768885°,
when the height at the right face exceeds $3+h$. The probe still
has to clear the lip **before** reaching that face. In the trial
just below the first access root, the right endpoint is free at
5.91832 Å. A barrier crosses the plane at $x=8.90966$ Å. Both
crossings of the route occupy one free piece while the window lies
in the other. This is a useful test even for a method that checks
whether both arms are connected.

## Checks and scope

The independent predictions preceded DFND measurement. At each trial
the reference supplies a free endpoint and segment or a full-width
barrier at a fixed $x$. The six extra checks at 5.5 Å use slopes
$1/16$, $1/4$ and two slopes within $10^{-9}$ of each root, one on
each side. The continuous result comes from the two inequalities.

The [runner](../../devtools/benchlab/u_tilt_study.py) passes positions
and normals to the direct section calculation. Strict DFND clipping
in Python and Rust gives identical observations on the same SciPy
mesh. Each run checks 89 node and six hull patch witnesses against
the physical partition. The parent and children retain the original
mouth identities and supports. Section clipping runs in Python for
both backends. A second construction slices [verified 3D power
cells](../../devtools/benchlab/bend_section_reference.py) and matches
all pieces, perimeter assignments and station locations. The two
constructions share the power-cell principle. The segment and barrier
predictions are independent of both.

**All 44 trials match.** In 25 trials no opening lies on the plane.
In nine an opening lies beyond a barrier. In ten the station can reach
it, eight times at the side window and twice at a terminal. Repeated
planes and deliberately chosen controls preclude a frequency or
probability interpretation.

## What to test next

**Follow-up on 16 December 2026.** The [slab experiment](u_departure.md)
now covers the three horizontal levels below and two inclined cuts.
The [review](confinement_and_percolation_review.md) compares its role
with a cheaper directional test.

Keep the opening identity, its role for the route, station position,
orientation, scale and connected section with each observation.
The horizontal cut and the shorter secant illustrate how two
agreeing choices can miss access between them. Finding a favorable
tilt alone cannot classify an entire channel.

The [local exit plan](feature_and_motif_development_plan.md#4-measure-local-exits-and-lateral-enclosure)
also asks about neighborhoods of finite width. For review under #180,
fix a reference plane through $p$ with unit normal $n$. For each
opening $O$, measure the smallest necessary departure from the plane,

$$
D(p,n,O)=\inf_{\gamma:p\to O}\ \max_{x\in\gamma}|(x-p)\cdot n|.
$$

Restrict paths to the same strictly free region inside the hull and
stop at the first exit. Test reachability in successively wider slabs,
keeping artificial cut faces separate from physical openings. At an
infimum a path may only approach contact. Keep attainment separate
from the numerical bound. Start with the known horizontal thresholds
at 5.5, 6 and 7.5 Å in the two arms. Check whether a small displacement
recovers a window and how much the answer changes with the reference
normal. This proposal retains orientation dependence explicitly.
The catalogue decision remains open. No public behavior changed.

## Reproduction

The protocol and predictions were fixed at `e59bbaa`. The replay,
[figure](../../devtools/benchlab/plot_u_tilt.py) and records are at
`c7b44f5`. Preserve the scientific attribution recorded by the
editable installation. The compressed measurement SHA-256 is
`b6761f1552c3bb02f91be01af71f38e1a646305c393985fd709f32fe5897ec7f`.

Use the [one-worker environment](square_window_passage.md#evidence-and-reproducibility)
on Ixtlilton with the locked Rust companion and an empty task directory
`T`. Run sequentially. The plot reads the committed record.

```bash
python -m devtools.benchlab.u_tilt_study "$T/study.json.gz"
python -m devtools.benchlab.plot_u_tilt "$T/figure.png"
python -m pytest --receptor=llm tests/test_u_tilt.py
```

The dual replay took 79.05 s and peaked at 185,056 KiB RSS on one
low-priority CPU with Python 3.14.10 and SciPy 1.18.1. It includes
repeated 3D certification. The figure reproduced byte for byte.
The 72 focused tests passed in 48.70 s. Ruff, focused mypy and the
report and offline comparative checks passed. Full-suite, package,
platform and remote CI checks remain on the [normal checkpoint
route](../forgejo_receiving_2026_11_20.md).
