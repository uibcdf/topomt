# Which openings can a probe reach sideways?

**16 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180) ·
[Prior predictions and cost protocol](section_openings_protocol.md)**

An opening can lie in the plane of a route section and still be unreachable
from the route in that plane. A bend in another arm can lead back to the
same plane on the far side of a wall. The offset fork below gives a continuous
example with known width. Keep three questions separate.

1. **Presence.** Does a physical opening of this wet component meet the cut?
2. **Access.** Does the free part of the cut containing the station reach it?
3. **Exposure.** Over what length, width and range of probe sizes does such
   access persist? Keep the [angular distribution](angular_access.md) and
   whether this leads down another arm.

The first two can be checked for a selected plane. They do not establish
broad percolation. The morphology decision under #180 remains open.

## What the cuts show

The [runner](../../devtools/benchlab/section_opening_study.py) replays the
[earlier routes](route_escape.md) and adds one control. A trial fixes a
station, normal, wet parent and terminal pair. Count each physical opening
of that parent once per trial, including terminal openings. Some trials
share a plane. The counts below are cumulative sets of candidates or
witnesses, independent of the number of paths to the same opening.

| Case | Trials | Pairs | Carrier survives | Opening in plane | Reachable in plane | Four rays | Rays with turn | Straight to target | Target with turn |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 120° bend | 36 | 72 | 6 | 3 | 3 | 2 | 2 | 3 | 3 |
| Y | 8 | 24 | 5 | 1 | 1 | 1 | 1 | 1 | 1 |
| Four-arm crossing | 15 | 60 | 30 | 22 | 22 | 18 | 22 | 18 | 22 |
| Paired junctions | 28 | 112 | 28 | 20 | 20 | 16 | 20 | 16 | 20 |
| Offset fork | 20 | 80 | 38 | 28 | 14 | 10 | 14 | 12 | 14 |
| **Total** | **107** | **348** | **107** | **74** | **60** | **47** | **59** | **50** | **60** |

The carrier test rules out 241 pairs. Exact intersection eliminates 33
more. The numbers of trials still needing a path search are 73 and 49
respectively. Both filters preserve every successful path of the original
search. Three accesses are to terminals on the bend. The other 57 lead
to side openings. The direct target recovers the terminal missed by the
transverse frame on the bend.

**The last column is exploratory.** After inspecting the misses we tried a
right-angle turn towards the target. This recovered ten further accesses
over straight targeting. Every one of the 60 paths passed the original
steric and opening checks. The short search leaves 14 pairs unresolved.
The full reference sections place all 14 on the other side of a wall.
A fresh test must allow multiple pieces of one opening, oblique passages
and failures requiring more turns. These counts measure coverage on the
tested cuts, with no general guarantee for the short search.

## A whole interval on the fork

The [input](../evidence/dfnd_section_openings_v1/offset_fork.json) has
lattice spacing $a=2.5$ Å, atomic radius 1.25 Å and probe radius 0.9375 Å.
The expanded radius is $R=2.1875$ Å. The main route runs west to east along
$y=z=0$ from $x=-3a$ to $3a$. At $x=-a$ a branch goes north, turns east
and leaves to the north at $x=a$. At $x=a$ another branch runs south.
One wet component connects the four exits.

In the plane $x=a+\delta$ both side openings meet the cut exactly when

$$
t=|\delta| < d_* = \frac{a-\sqrt{2R^2-a^2}}{2}
  \simeq 0.338914\ {\rm Å}.
$$

To see this, consider the square of the missing lattice site on each
exit face. For $0\le t,u=|z|\le a/2$ the nearest occupied site is at
squared distance $\min((a-t)^2+u^2,t^2+(a-u)^2)$. Its maximum over $u$
occurs at $u=t$, where the increasing and decreasing terms cross.
Require strict excess over $R^2$. Every other site square is covered.
The computed projection bounds of both patches enclose the same limits
to within $10^{-15}$ nm.

For $t<d_*$ move from $z=0$ to $z=t$ and go south. Each lattice layer
along that arm has the same missing center or fewer obstacles. The step
is clear because the $y=0$ row is vacant at $z=0$ and
$t^2+(a-t)^2>R^2$. In contrast, the intact row at $x=y=a$ covers
the cut from $z=-a$ to $a$ at $y=a$, since $d_*^2+(a/2)^2<R^2$.
This proves separation from the north exit throughout the interval.
The straight center ray south touches at $t=0.3125$ Å and fails at
0.32 Å. A step of 0.20 Å in z also works in both of those trials.

Thus the interior of the 15 Å route has **9.661086 Å without a coplanar
exit, 0.677828 Å with access south and 4.661086 Å without a coplanar
exit**. This uses the geometry between the samples. The terminal planes
at the ends are separate. A three-dimensional path to the north exists
even at the first junction where its transverse plane meets no opening.
Changing the tangent or permitting a slab can change the result.

## How the search and reference differ

The [search](../../devtools/benchlab/section_openings.py) caches the range
of vertex projections of the triangles carrying each opening. Strict
separation rejects the opening. Ties survive. On demand, split the
actual hull patches by power cells. Within each power triangle the
limiting ball is fixed, including when its atom lies off the hull face.
Intersect with the plane. Squared power is convex, so its maximum on a
cut occurs at a vertex of that cut. Keep the largest strictly positive
value per opening with lexicographic tie breaking. This supplies a target
$q$ and an opening ID. Maximum power need not maximize radial clearance
for unequal radii.

Try the segment $[p,q]$. For the exploratory turn, project $q-p$ onto
each transverse frame axis in turn. Require a strictly interior elbow
and check both segments against all expanded atoms. One target can miss
a reachable piece. A failed search cannot certify confinement.

The independent power-cell topology and planar partitions distinguish
presence anywhere from access within the station's piece. We reused the
checked bend cuts and recomputed the other planar partitions. Across five
strict Python DFNs we checked 399 node and 41 hull-face witnesses. The
previous four parent and opening records agree with their frozen receipts.
The bend has a second wet component outside the chosen parent. The
[tests](../../tests/test_section_openings.py) replay the targets, verify
each segment and locate the final crossing again. The new study uses
existing native outputs and leaves the public catalogue unchanged.

## Additional cost on Ixtlilton

Median milliseconds per case on one low-priority CPU, four repetitions.
The first four searches rotate order, include their own setup, and locate
distinct successful endpoints on the same received DFN. The first three
use four rays and try the original turn only on empty trials.

| Case | Original | Carrier first | Exact patches first | Straight to target | Target with turn, separate run |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bend | 694.6 | 106.5 | 404.0 | 416.5 | 339.6 |
| Y | 78.1 | 52.0 | 80.5 | 79.8 | 71.8 |
| Four arms | 378.4 | 376.5 | 407.5 | 209.6 | 54.0 |
| Paired | 367.0 | 380.7 | 392.2 | 184.4 | 54.8 |
| Offset | 302.9 | 299.7 | 343.3 | 163.3 | 82.9 |

The last column includes patch construction and segment checks. It reuses
the owner of the selected target. Independent lookup runs afterwards.
On the four-arm control fresh lookup alone took 305.9 ms in the original
search. On the bend the original search itself took 657.4 ms. The cheap
carrier test helped most when it skipped many empty planes. The cost of
partitioning can exceed the saving on short routes. Keep these experiments
off the default path.

Input receiving, route preparation and reference work are outside those
medians. Full runs in table order took 36.25, 15.00, 24.03, 23.23 and
33.20 s, peaking at 318352, 187824, 172424, 171764 and 175512 KiB RSS.

## Reproduction

Use a fresh scratch directory `$T`, one low-priority CPU and single-threaded
numerical libraries. The [offset fork record](../evidence/dfnd_section_openings_v1/offset_fork.json.gz)
and four other frozen runs in its directory
retain inputs by digest, reference topology, physical IDs, section results,
paths and attribution. The optional shared certificates have pinned hashes
in the [route runner](../../devtools/benchlab/route_escape_study.py).
Omit `--certificate` to reconstruct them. Compare the scientific data
separately from attribution versions and elapsed time.

```bash
D=/fast_data_2/MolI/topomt/local_data/benchlab
python -m devtools.benchlab.section_opening_study curved_tube_120 "$T/bend.json.gz" --repeats 4 --certificate "$D/further-concavity-controls-2026-12-05/curved_tube_120/1_4/certificate.json"
python -m devtools.benchlab.section_opening_study branched_tube_y "$T/y.json.gz" --repeats 4 --certificate "$D/catalog-topology-2026-12-05/branched_tube_y/2_4/certificate.json"
for name in four_arm_crossing paired_channel_junctions offset_fork
do
    python -m devtools.benchlab.section_opening_study "$name" "$T/$name.json.gz" --repeats 4
done
python -m pytest -o addopts='' -q -s tests/test_section_openings.py
```

The local checkpoint passed 80 focused tests covering these sections,
the cube, angular patterns, area measurements, escape routes and turns,
reader examples, reporting and comparative findings. Repository Ruff and
formatting, mypy on the six changed Python files and the two offline
indexes passed. Full-suite, package and platform checks remain with the
[normal checkpoint](../forgejo_receiving_2026_11_20.md).
