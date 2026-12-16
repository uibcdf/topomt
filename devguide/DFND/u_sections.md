# Which arm reaches the side window?

**16 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180) ·
[frozen predictions](u_section_protocol.md) ·
[measured sections](../evidence/dfnd_u_sections_v1.json.gz)**

A 1.4 Å probe in the left arm of this U can reach the side window
without changing height at 6 Å. At 7.5 Å it has to descend first.
A probe in the right arm can use the window at either height. All
three mouths belong to the same channel.

![The central barrier separates the two arms at 7.5 Å. A narrow connection below the barrier lets both arms reach the side window at 6 Å.](../evidence/dfnd_u_sections_v1.png)

The left view cuts the expanded spheres at $y=0$. The horizontal
views cut those spheres at the two marked heights. The probe center
can occupy the pale green areas. The navy line is the prescribed
route between the upper mouths. The figure uses floating point for
display. The tests use rational geometry.

## The control and its prediction

Start with the [open U](../../docs/content/benchlab/synthetic/open_u_channel/index.md).
Removing four atoms on its right face opens a window. The original
104-atom control and the 100-atom variant have the same center hull.
Both admit the same route through two beveled turns. The independent
[reference](../../devtools/benchlab/u_section_reference.py) checks each
of the five segments against every expanded atom. At the stations
below it checks straight connections or proves that a line of closed
obstacles spans the section.

| Height in the modified U | Arms connected in the cut | Window reached from left | Window reached from right |
| --- | --- | --- | --- |
| 5.5 Å | Yes | No | No |
| 6 Å | Yes | Yes | Yes |
| 7.5 Å | No | No | Yes |
| 9.5 Å | No | No | No |

For the inner atom rows the distance in height needed to clear the
midline between two centers is $h=√(R^2-a^2)$ with expanded radius
$R=3.28$ Å and half-spacing $a=1.5$ Å. The [row coverage argument](u_section_protocol.md#predictions-independent-of-the-measured-graph)
gives three distinct transitions.

| Height (Å, rounded) | Event with increasing height |
| ---: | --- |
| 5.916916 | The side window opens just above this level. |
| 6.083084 | The two arms separate on the horizontal cut. |
| 9.083084 | The side window closes. |

The common escape interval is only **0.166168 Å** wide. Its endpoints
are excluded under strict clearance. A grid at half-integer heights
5.5, 6.5, 7.5 and 8.5 Å would miss the shared access entirely.
The analytic interval uses the received binary64 nm values with
96-bit outward square root bounds. The section algorithm was tested
on both sides of each threshold within $10^{-10}$ Å. The interval
width comes from the construction. The tests do not infer a continuous
profile by interpolating sampled sections.

## How to test a section

The [planar calculation](../../devtools/benchlab/transverse_exits.py)
receives the steric model, one or more free interior positions and a
normal. Intersect their plane with the convex hull. For these small
hulls it suffices to intersect all vertex pairs and take the planar
convex hull of the resulting points. This includes every true hull edge.
The extra chord intersections lie inside the section.

Use the DFND power partition on the resulting polygon and on each of
its edges. Locate the stations and one witness from every connected
free edge interval in the polygon partition. A station can reach an
interval precisely when they share a connected free piece. The path
may turn within the plane. Retain the two intervals when one edge has
a blocked middle, even if they join through the interior. A strict
tangency can change connectivity without a measurable change in area.

The [replay](../../devtools/benchlab/u_section_study.py) locates each
free edge witness on the three-dimensional DFN. Each free interval
is connected and lies on the hull, so its witness identifies the
receiving opening for that interval. The record separates the openings
present on the plane from those reachable at each station. Membership
indices belong to a single cut. Matching across cuts uses physical
openings and their support.

At each beveled turn the section meets the opposite upper mouth.
The blocked central row prevents a path to it in that section. The
four oblique cuts across the two controls all reject that apparent
exit. In a separate [unit control](../../tests/test_u_sections.py)
a direct segment hits a sphere while a three-segment detour connects
the stations within their plane. Counting intersections would give
false access at the turn. Checking only the direct segment could
miss a real connection.

## Comparison with the validator and Topography

All **34 stations on 20 planes** match the independent predictions.
The 3D validator checks the component, physical openings and witness
locations. The analytic row barriers and clear segments check the
in-plane decisions independently. A 3D connectivity certificate alone
cannot certify the restriction to a plane.

| Control | 3D regions | DFN node witnesses | Hull patches | Section boundary witnesses | Public result |
| --- | ---: | ---: | ---: | ---: | --- |
| Original | 1 | 85 | 4 | 2 | One Channel with two Mouth children |
| Side window | 1 | 89 | 6 | 8 | One Channel with three Mouth children |

The two clipping backends agree on the same SciPy mesh. The section
calculation and point location run in Python in both replays. Each
opening in the parent depth profile retains the patches of the matching
mouth. The right window is `MOU-3` in this recorded query. The original
two mouths retain their physical positions even though their patch
indices change between models.

## What to carry forward

For a bent route, report which opening a probe can reach **from a
specified station within a specified section**. Retain other exits on
the plane, the full 3D destinations and the query identity separately.
The [straight study](route_enclosure.md) bounds lengths continuously
in a prism. This experiment transfers the local decision to a bent
path with a third exit. It leaves route selection, section orientation
at a sharp turn and intervals between stations open. No public
promotion rule changes.

The [120° tube follow-up](bend_sections.md) checks paired secants
on a recovered route. The extra pieces on the interior cuts all
belong to a separate pocket. Close to a terminal mouth changing the
plane can change access at a fixed station.

The [tilted U study](u_tilt.md) returns to the same side window.
The horizontal cut and two secants at 5.5 Å all miss an interval
of tilted planes that let the probe reach the window from the left.

## Disjoint volumes and repeated visits

**16 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179).**
The [predictions](../../docs/content/benchlab/synthetic/open_u_channel/arm_protocol.md)
in `7c36a57` use the earlier split height. The [arm notebook](../../docs/content/benchlab/synthetic/open_u_channel/arm_support.ipynb)
and [two profiles](../../docs/content/benchlab/synthetic/open_u_channel/index.md#what-changes-when-we-open-a-side-window)
in `674cf0f` use the same original and edited systems. Both retain
one `Channel`. Both top mouths retain their area. In the edited U
the right window is a third `Mouth`. Each ID belongs to its own query.

Keep all atoms and clip only the domain above the chosen height.
At 6.083 Å both upper anchors belong to one checked region. At
6.084 Å they belong to two different regions. In the second model
the upper part of the window stays with the right region. These
are 3D checks on restricted domains. The row proof above supplies
the separate horizontal access decision. A path in an upper slab
can change height. A path in a horizontal plane cannot.

| Free part | Original volume (Å³) | With window (Å³) | Original wall (Å²) | With window (Å²) |
| --- | ---: | ---: | ---: | ---: |
| Below 6.083 Å | 106.20162 | 110.44444 | 131.36956 | 138.05578 |
| Strip between cuts | 0.02537 | 0.03225 | 0.04374 | 0.05547 |
| Upper left | 54.70793 | 54.70793 | 74.17352 | 74.17352 |
| Upper right | 54.70793 | 83.73251 | 74.17352 | 94.34599 |
| Whole | 215.64285 | 248.91713 | 279.76034 | 306.63076 |

Volumes refer to center space and walls to exposed expanded spheres.
The [box partition](../../devtools/benchlab/corridor_bins.py) checks
the clipped vertices against the power-cell support. A separate
integration over the full hull checks volume, hull area, total wall
and the wall of each source atom. The coarse partition leaves a
0.25 Å strip. Subdividing it leaves only 0.001 Å between the bounds.
Each coarser value is recovered, including the wall splits. Both
integrations use the same flux primitives. The validator independently
constructs and checks the upper region partition and its volume
allocation. The analytic width integral checks the small window area
without these flux primitives.

The window area is 7.363773 Å². Halting the integral at the two
cuts gives 0.059540 and 0.060303 Å², rounded. The original row
barrier at `z = 9 − h` lies between them. As a follow-up, evaluating
the primitive at both outward bounds of that root places the fraction
reachable from both arms at fixed height between **0.809415% and
0.809416%**. The interval follows from monotonicity of cumulative
area. This refinement leaves the strip in the volume table unassigned.
In 3D the whole window remains reachable from either arm.

Each visit starts and ends at an exact parameter of a path segment.
Arc lengths use outward square roots. The 23.297056 Å path crosses
the 4.8 Å plane at both bevel midpoints, 8.648528 Å apart along
the path. It visits ten spatial bins in thirteen intervals. Three
layers occur twice. Reversal preserves the lengths and reverses
the visit order. A positive segment shared by two bins or an
isolated contact with an extra bin requires separate treatment.
The current reader rejects those cases.

### Reproduce the arm experiment

In an empty scratch directory `T` run the two studies sequentially.
The [tests](../../tests/test_u_arm_support.py) pin the two archive
hashes, replay the current strict path and public mouth assignments,
and check the saved integrals. The full commands below rebuild
the two 3D certificates per system.

```bash
python -m devtools.benchlab.u_arm_support original "$T/arm_original_v1.json.gz"
python -m devtools.benchlab.u_arm_support window "$T/arm_window_v1.json.gz"
python -m pytest --receptor=llm tests/test_u_arm_support.py tests/test_u_sections.py
```

The default 128-bit volume run on the upper window domain left the
requested precision unresolved. The [study](../../devtools/benchlab/u_arm_support.py)
uses 256 bits with a 512-bit retry available. Both final cases resolved
at 256 bits. The required width stayed at $10^{-12}$ nm³ for volume
and $10^{-12}$ nm² for area. On one CPU the original took 161.00 s
and 182464 KiB peak RSS. The window took 158.76 s and 182284 KiB.
These measurements include the reference calculations. The new
experiment uses Python strict clipping. The earlier two-backend
section comparison covers its own scope.

## Finding the first connection from the upper face

**16 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179).**
The [protocol](../../docs/content/benchlab/synthetic/open_u_channel/join_protocol.md)
in `b2c3dce` withheld the earlier height calculation from the search.
This is a recovery test on two known examples. The [notebook](../../docs/content/benchlab/synthetic/open_u_channel/first_join.ipynb)
shows the two initial probes of the height range that lead to
a crossing and a barrier. The [results](../../docs/content/benchlab/synthetic/open_u_channel/index.md#can-we-find-the-split-without-supplying-its-height)
retain the entire history and the four checked region assignments.

For fixed anchors $a,b$ on the top face and a fixed steric model let
$C(t)$ mean that a strictly free path between them exists inside the
hull with $z\ge t$ everywhere. If $C(t)$ holds, that same path
establishes $C(s)$ for every $s<t$. Bisection therefore brackets
the supremum of feasible floors. A path in the plane $z=t$ has
no such guarantee under a change of height. The two-ball example in
the protocol loses in-plane connectivity again at the lower ball.
The slab keeps the earlier crossing. Equality at the U threshold
leaves only tangency, so the limiting descent is an infimum.

1. On the rectangular upper face, clip the two-dimensional power
   cells once. Within each owner polygon the minimum power equals
   that owner's squared distance minus squared expanded radius.
   Convexity places a maximum at a vertex. Choose a maximum in
   each connected free piece, resolving ties lexicographically.
   Only for equal radii does this score also maximize the minimum
   center distance. Match the anchors to separate original openings
   on the same finite DFN component. The parent label never enters
   the geometric decision.
2. The [search](../../devtools/benchlab/face_join.py) caches horizontal
   squared distances for the two vertical legs and the floor crossing.
   At each floor it needs just vertical distances for the atoms close
   enough to obstruct a leg. Check hull containment too. Recheck the
   final witness against all atoms in the independent segment reader.
3. A vertical plane between the anchors must intersect every path.
   Use the midpoint along their largest horizontal separation.
   Covering even the bounding rectangle above the floor suffices.
   Test retained free vertices of its planar power cells and new
   vertices at the floor. All chords from free vertices include
   every possible new free vertex. A chord between two covered
   vertices of one cell stays inside the owner's ball. Extra chords
   lie in the same cell. Any free point defeats this particular proof.
4. On a miss by both tests, [clip in 3D](../../devtools/benchlab/slab_exits.py).
   The fallback also handles a displaced wall and a passage requiring
   a turn. The search checks the whole domain if it has found no
   positive witness by the end of its budget. A wide interval remains
   unresolved. A disconnected pair in the whole domain is rejected.

### Recovered heights and cost

For each U the 31 bisection decisions comprise 16 verified paths
and 15 complete barriers. All 62 decisions agree individually with
full spatial clipping. In each model the floor at 6.08308381587 Å
gives one region and the floor at 6.08308382146 Å gives two
(values rounded). The independent validator rebuilt both clipped
boxes with every atom retained. The [study](../../devtools/benchlab/u_join_study.py)
compared the resulting brackets with the earlier analytic result only
after both searches and all four checks. The observed width of
$5.59\times10^{-9}$ Å describes numerical resolution for these exact
inputs. Physical coordinate accuracy remains a separate question.
The third mouth increases the right-arm volume and leaves this
particular transition unchanged.

The [initial run](../evidence/dfnd_u_join_initial_v1.json.gz)
at `673c205` clipped the entire domain before bisecting. The follow-up
at `b985050` prepares the top partition once and defers that clip.
In both U cases the first midpoint already provides a path. The
[tests](../../tests/test_face_join.py) compare all intermediate decisions
and the exact reference receipts, including the four certificate hashes.

| One CPU, median process time in ms | Original U | With window |
| --- | ---: | ---: |
| Initial geometric search with preparation | 284.80 | 269.38 |
| Deferred geometric search with preparation | 49.80 | 48.19 |
| Repeat 31 decisions with prepared path and barrier | 13.97 | 14.95 |
| Repeat the same 31 by spatial clipping with cells ready | 328.99 | 338.33 |

Three sequential trials per version used `time.process_time` on
Ixtlilton. Start after loading the steric model. Include anchor choice,
solver construction and `search` with width $10^{-9}$ nm in the first
two rows. For the last two rows replay just the midpoints in order
with `decide` and `spatial` after one untimed spatial call. Exclude
building the native graph, mapping the anchors and independent checks.
These timings concern a small pair of favorable inputs. Both versions
retain the same outcome even where shortcuts fail in the unit controls.

To reproduce the optimized study use a fresh output in `T`.
The complete run took 65.14 s and peaked at 169964 KiB RSS on
one CPU, including strict Python DFND and all four reference checks.
Ordinary detector calls perform none of this work.

```bash
python -m devtools.benchlab.u_join_study "$T/join_v1.json.gz"
python -m pytest --receptor=llm tests/test_face_join.py tests/test_u_departure.py tests/test_oblique_window.py
```

Keep the direction, selected openings and probe attached to the
result. Distinct top pieces can belong to a single opening around
the hull. A general fork still needs support beyond a pairwise
height. The current automatic choice requires two pieces and a
rectangular upper face. Reference replay here requires a box hull.

## Reproduction

The predictions and inputs were fixed at `b3d19d1`. The estimator and
evidence are at `6f04ad3`. Use those commits for source identity and
retain the scientific attribution as recorded by the editable install.
The compressed record has SHA-256
`f35bdf22c87032e6e265fa2693fe08c0fe0852742f5fcb18e66b1e187cd6a702`.

Use the [same one-worker setup](square_window_passage.md#evidence-and-reproducibility)
with strict shared faces, face-based dry grouping and no size filter.
Run in a fresh scratch directory `T`. The plot reads the saved study.

```bash
python -m devtools.benchlab.u_section_study "$T/u_sections.json.gz"
python -m devtools.benchlab.plot_u_sections "$T/u_sections.png"
python -m pytest --receptor=llm tests/test_u_sections.py
```

The complete dual replay took 150.90 s on one CPU and peaked at
194,196 KiB RSS on Ixtlilton with Python 3.14.10 and SciPy 1.18.1.
This includes repeated independent 3D certification and witness checks.
The figure reproduced byte for byte in the same environment.
The combined 87 tests passed in 71.58 s, including the straight and
bent controls, opening geometry, reader examples and report checks.
Ruff, focused mypy, the report index and the offline comparative
checks passed. Full-suite, package, platform and remote CI evidence
remains on the [normal checkpoint route](../forgejo_receiving_2026_11_20.md).
