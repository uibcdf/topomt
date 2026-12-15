# Two paths through the helical tube

**14 December 2026 · [Forgejo #179](https://git.uibcdf.org/MolI/topomt/issues/179) · [Spatial step 4](spatial_characterization_itinerary.md#4-follow-a-corridor) · Partial**

The [BenchLab study](../../docs/content/benchlab/synthetic/helical_tube/routes.md)
shows why a channel needs a choice of route objective. The two
[protocols](../../docs/content/benchlab/synthetic/helical_tube/corridor_protocol.md)
at `24f2784` and [the follow-up](../../docs/content/benchlab/synthetic/helical_tube/clipped_protocol.md)
at `0ce41e7` preserve the order of the experiments. The earlier
physical results were known. No reference path interior entered
either search. Feature promotion, the strict DFN and the public
centerline API remain unchanged.

## What transferred from the bend?

Use the original 384 identical argon spheres in the closed hull of
their centers. Compute in the received binary64 nm model, using
exact rational operations for clearance and incidence. The explicit
triangular hull limits (384 centers, 244 facets) reproduce both
earlier model digests. The general hull and power checker defaults
remain unchanged. Reuse the [existing topology certificates](notebook_laboratory_checkpoint.md#solid-controls-wall-contacts-and-helical-passage-2026-12-05).
Match their complete opening supports with the Python strict graph
before comparing routes.

| Probe (Å) | Regions / openings | Wet witnesses / boundary patches | Public result |
| ---: | --- | --- | --- |
| 1.4 | 1 / 2 | 511 / 26 | Channel and two mouths |
| 2.2 | 3 / 3 | 386 / 21 | Channel, pocket, void and three mouths |

Select the unique two-opening component and orient from lower to
higher z. The [bend selection](automatic_corridor.md) attains the
same two extremal points at both probes, with local radii of 3.305296
and 3.372452 Å. The extra upper mouth at 2.2 Å belongs to the pocket.
Repeat with the two supplied endpoints as a separate control.

The [first search](../../devtools/benchlab/helical_study.py) uses
2,377 tetrahedra. The 84-face separating cut gives an upper bound
of 2.566635 Å at triangle (0, 1, 5). Keep the clear empty sphere
centers inside the hull (1,151 and 771). Join neighbors and try
all direct connectors to the held ends. Check every proposed segment
against all atoms. The widest path reaches 2.365489 Å at both probes.
The length search returns 80.743204 Å at 1.4 Å. Even with supplied
ends it takes 80.360473 Å where a checked 35.022292 Å path exists.
This misses a shorter route in the proposal stage. DFND and the
reference agree about connectivity.

## Complete clipped cells and an exact upper bound

[Clip each nearest-site cell](../../devtools/benchlab/helical_clipped.py)
to the original hull. Common radii make the bisectors independent
of probe. For each site retain its bounding box and all planes with
at least three incident vertices. Reconstruct every vertex of this
bounded relaxation from its planes with the validator. Require an
exact match with the clipper. Every retained vertex satisfies every
omitted inequality, so by convexity the complete intersection is the
same. Recompute geometric edges, merge coincident rational vertices
and take the union of edges. The 384 cells yield 3,269 vertices and
6,656 edges. This check shares the model and plane conventions with
the validator. It exercises distinct constructions of the vertices.

For an upper bound work on **all** these edges before filtering by
probe or adding straight shortcuts. In one cell, exclusion amounts
to removing the closed ball around its site. The
[convex-cap proof](reference_validator_power_cell_construction.md#local-completeness-lemma-a-convex-polytope-outside-one-ball)
also applies on shared faces and hull faces. Thus every continuous
crossing between the terminal supports induces a connection on this
graph at the same strict threshold. Join each virtual terminal to
every vertex on its complete supporting triangles, charging the
squared distance to the nearest site at that vertex. This relaxes
the original patch and endpoint restrictions.

Score each geometric edge by the minimum squared distance to any
atom center on its closed segment. At the widest graph score the
strict flood from the lower virtual terminal reaches 197 vertices
including that terminal. The upper terminal is absent. The only
edge leaving the set at equality is (1166, 1228) in the archived
ordering. All other edges across this cut are worse. The physical
curve reaches the same squared score exactly, for either endpoint
policy and both probes. The supremal probe radius is about
**2.3654894694 Å**. Equality means contact and blocks passage.
The automatic curve reaches it inside segment 10 counting from one,
26.129262 Å from the lower mouth, at atoms 111, 114 and 134
(zero-based). This closes the gap from the first cut without
claiming a unique axis.

## Route selection and checks

For the [candidate search](../../devtools/benchlab/helical_paths.py)
keep 1,280 and 861 free vertices, including 129 and 90 on the hull.
Attach the held endpoints by strictly clear chords. Compare widest
then shortest at that capacity, shortest at the query probe, and
a bounded search tracking signed positive-x ray crossings in xy.
The search cost rounds each edge length up to a multiple of
$10^{-12}$ nm. Recompute reported lengths with intervals. Keep the
original paths and greedily take the farthest visible forward step
preserving the crossing count and, for the widest curve, its minimum.
Partial counts are limited to −3 through 3. Discard repeated-station
winners. This heuristic can miss alternatives.

| Automatic selection | Probe (Å) | Initial / final length (Å) | Limiting radius (Å) | Projected turns |
| --- | ---: | --- | ---: | ---: |
| Widest | Both | 84.700053 / 83.794142 | 2.365489 | 1.60233 |
| Length | 1.4 | 33.024277 / 32.116328 | 1.420777 | 0.60233 |
| Zero ray crossings | 1.4 | 33.386790 / 31.748453 | 1.420777 | −0.39767 |
| Length | 2.2 | 84.554187 / 83.019210 | 2.205503 | 1.60233 |

The low-probe order changes after shortening. Each short candidate
uses a boundary station. The −2 crossing proposal passes within
0.002 Å of the z axis. The axis is not an excluded set here.
Different counts do not establish distinct tunnels. We have neither
a global shortest-path proof nor an exclusion of all short paths at
2.2 Å. With the original endpoints the 1.4 Å zero-crossing route
takes 31.750446 Å with limit 1.421224 Å versus 35.022292 Å with
limit 1.492150 Å for the supplied path. At 2.2 Å the supplied
87.929970 Å detour works despite nine blocked nominal segments.

[Replay](../../devtools/benchlab/helical_receiving.py) checks the
segments with the validator, then follows the physical points on
the original strict DFN in both directions. Use closed bounding boxes
to screen carriers, retaining ties at shared vertices and edges.
Require identical reverse incidence and the expected opening pair
on component 1. Archive the closed-hull automatic routes and clear
reference controls. A separate test also traces the displayed
shortcut after moving intermediate station 6 inward by 1/1024 of
its displacement to the mean. It still connects mouths 1 and 2.
The [offline reader](../../docs/content/benchlab/synthetic/helical_tube/inspect_routes.ipynb)
independently checks clearance and containment for the displayed
pair and two controls. It uses the saved upper bound.

## Reproduction

Run each stage separately from the root in a bounded scratch directory
with one worker and one thread per native pool. Follow-up stages read
the pinned repository inputs. Compare regenerated files with the
corresponding archives in the case directory.

```bash
python -m devtools.benchlab.helical_study 0 "$TMPDIR/corridor_1_4_v1.json.gz"
python -m devtools.benchlab.helical_study 1 "$TMPDIR/corridor_2_2_v1.json.gz"
python -m devtools.benchlab.helical_clipped "$TMPDIR/clipped_v1.json.gz"
python -m devtools.benchlab.helical_receiving "$TMPDIR/passages_v1.json.gz"
python -m devtools.benchlab.route_view helix "$TMPDIR/helix.html"
```

On Ixtlilton with `MolI_dev@3.14`, one idle-priority CPU, 2 GiB
address space and 300 CPU seconds per calculation gave these costs.
The timings include checks and apply to the development experiments.

| Stage | Elapsed s | User s | System s | Peak RSS KiB |
| --- | ---: | ---: | ---: | ---: |
| First search at 1.4 Å | 55.66 | 54.36 | 0.39 | 336492 |
| First search at 2.2 Å | 44.58 | 43.34 | 0.38 | 334356 |
| Clipped cells and both searches | 179.28 | 173.17 | 0.37 | 168644 |
| DFN replay at both probes | 84.80 | 83.68 | 0.43 | 367604 |

In a development notebook at the repository root, use the existing
TopoMT addon and close the view when done.

```python
from devtools.benchlab.route_view import scene

view = scene('helix')
view
```

The standalone capture uses unsmoothed 0.35 Å display tubes and
translucent atoms. The local Python exporter reported
`0.24.0+501.g2a58c31d` and the browser bundle `0.25.0+24.g96a25901`.
The rendered scene was inspected despite this version warning.
This is evidence for these development artifacts only.

The 170 focused checks passed in 88.03 s elapsed with peak RSS
483148 KiB. They include hull incidence, both helical searches,
clearance and passage checks, the preceding tube controls, the viewer,
attribution, documentation and reporting. Ruff, targeted mypy, the
report and comparative indexes and the single-worker strict Sphinx
build passed using local dependencies and cached Conda extensions.
All seven downloads and the capture matched the originals. The
notebook reproduced its text and figure byte for byte from the built
downloads in an isolated directory. Full-suite, package and platform
checks remain with the [normal cycle](../forgejo_receiving_2026_11_20.md).

## Next control

**Update, 14 December 2026.** The [toroidal study](toroidal_circuit.md)
completed the control below. Resume with transverse sections.

Test a [toroidal cavity](../../docs/content/benchlab/synthetic/toroidal_void/index.md)
with no mouths. Recover a closed cycle without supplied stations at
0.53 Å and check the 1.4 Å negative control. Use the independent
blocked axis and covered half-plane to interpret winding. Then resume
transverse sections and wall support. Unequal radii, rejoining arms,
automatic junction cuts, performance and public delivery remain open.
