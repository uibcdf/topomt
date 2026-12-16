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
