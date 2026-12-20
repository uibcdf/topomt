# A winding transition inside one void

**14 December 2026 · [Forgejo #179](https://git.uibcdf.org/MolI/topomt/issues/179) · [Spatial step 4](spatial_characterization_itinerary.md#4-follow-a-corridor) · Partial**

[Study](../../docs/content/benchlab/synthetic/toroidal_void/circuit.md) ·
[Offline checks](../../docs/content/benchlab/synthetic/toroidal_void/inspect_circuit.ipynb)
· [Original reference](notebook_laboratory_checkpoint.md#toroidal-winding-and-enclosure--2026-12-05)

The strongest control is a physical change between consecutive binary64
probe radii. One `Void` survives without splitting and with no mouths.
A single permeable face patch closes. The probe loses the ability to
wind around the specified axis. The route is an evaluation of its owner.
No change to DFND, the public feature registry or promotion was needed.

## Questions in order

1. [Geometric protocol](../../docs/content/benchlab/synthetic/toroidal_void/circuit_protocol.md)
   at `b151107`. The old reference polygon and covered half-plane were
   known. The search uses the atoms, radii, closed center hull and
   z axis. It takes no reference stations or component IDs.
2. [DFN protocol](../../docs/content/benchlab/synthetic/toroidal_void/dfn_protocol.md)
   at `44a2fe5`, after saving the geometric result. Repeat the winding
   search from native witnesses without the geometric route. Compare
   reference representatives and paths after selection.
3. [Threshold protocol](../../docs/content/benchlab/synthetic/toroidal_void/threshold_protocol.md)
   at `203781a`. A pilot on the earlier saved graph had found a circuit
   after removing blocked chords. The geometric route had already passed
   the adjacent-probe segment checks. Test the shortcut on the current
   graph and run both DFND backends at the two new radii.

## What establishes an upper bound?

The [geometric search](../../devtools/benchlab/toroidal_circuit.py)
uses the same checked [clipped cells](helical_corridor.md#complete-clipped-cells-and-an-exact-upper-bound)
as the helix. The 240 equal atomic radii give ordinary nearest-center
cells independent of probe size. Reconstruct the vertices and edges
from their planes and check all omitted inequalities. The complete
graph has 1,665 vertices and 3,360 edges before exclusion. Score an
edge by the smallest squared distance to any atom center anywhere
on its segment. Use strict comparison against the squared sum of
atomic and probe radii. Retain isolated free vertices.

**Axis and barrier.** At 0.53 Å the complete z interval of the
bounding box is covered by four closed subintervals. At 1.4 Å the
slice y = 0, x ≥ 0 of that box is covered by 19 closed rectangles.
The tree bisects the longer side. Each leaf lies inside one expanded
ball by the corner tests and convexity. This uses neither graph and
rechecks the earlier axis and half-plane conclusions by a different
construction. No hull exclusion leaves were needed.

**Signed count.** Use the argument in [0, 2π) measured in turns.
For a directed edge avoiding the axis, add +1 for crossing the positive
x ray from negative y into nonnegative y and −1 for the reverse.
The change in continuous angle in turns is the difference of principal
arguments plus this integer. The half-open convention handles endpoints.
Assign integer labels along a spanning forest. If an edge disagrees
with the label difference, its tree path closes a walk with nonzero
winding. Delete the common stem and choose positive orientation. If
all edges agree, the sum telescopes on every closed walk. Cycle rank
alone cannot answer this question.

**Why the upper test covers continuous paths.** Connectivity alone
would not prove this. At all tested thresholds the axis is excluded.
Suppose all free edges of the clipped nearest-site graph have consistent
integer labels. At every free vertex define a real angle by adding
its label to the principal argument in turns. These angles extend
continuously along every free edge. They extend to the entire free
set as follows.

1. In a cell, cover the free set by the open convex caps in the
   [local completeness argument](reference_validator_power_cell_construction.md#local-completeness-lemma-a-convex-polytope-outside-one-ball).
   Each cap misses the axis, has a continuous choice of angle, contains
   a vertex and connects its vertices by edges within the cap. Normalize
   its angle at one such vertex. Its values then agree at every vertex
   and along every included edge.
2. Intersecting caps share a vertex or have overlapping portions of
   a free edge that together cover that edge, by the bridge step of
   the same argument. In the latter case each portion reaches an
   endpoint. The angles agree somewhere in the overlap by continuation
   on the edge. They agree throughout the convex overlap since their
   difference is a continuous integer. Thus they glue on the cell.
3. On a shared face, each connected free piece contains a shared
   vertex by the lower-dimensional cap argument. The continuous angles
   therefore agree on that whole piece. The finitely many closed cells
   intersected with the free set are relatively closed and cover it.
   Their real angles define a continuous angle everywhere in free space.

A global real angle returns to its starting value on every closed
curve. No such curve can have nonzero winding. This argument concerns
one specified excluded axis. It does not assert that the graph preserves
all homotopy or that every graph cycle is a physical hole.

Binary search over squared edge scores retains equality temporarily
to find the last nonzero cycle. At the winning score, **strict**
comparison leaves 88 free vertices and 120 edges in one component.
The archived labels satisfy all edge differences despite cycle rank 33.
This rules out winding at equality and at every larger probe by
containment. A 47-edge witness shortened to nine segments reaches
exactly that minimum. The supremal probe radius is about 1.02905858 Å.
Contact excludes equality. Neither uniqueness nor shortest length follows.

## Independent native search

[Native search](../../devtools/benchlab/toroidal_dfn.py) uses a
bipartite graph with a vertex for every interior region and another
for each two-sided permeable face patch (encoded as −1 minus its ID).
Require the closed hull, strict clearance, no mouths and no seams in
this experiment. Compute signed increments between exact witnesses.
When a convex carrier misses the axis, any continuous connection inside
it has the same angular increment as its chord, even if the chord
collides with an atom. A projected open semicircle containing its four
vertices suffices. For a carrier meeting the axis accept only clear
chords as positive evidence. Withhold an exhaustive negative claim
on any such component.

| Probe (Å) | Native regions / patches | DFN cycle rank | Cell graph rank | Winding owners | Public voids |
| ---: | ---: | ---: | ---: | --- | ---: |
| 0.53 | 547 / 607 | 149 | 175 | 1 | 89 |
| 1.4 | 40 / 35 | 7 | 11 | None | 12 |

Python and Rust gave identical complete native graphs and winding
results. Locate all 101 independent representatives in the appropriate
graphs. At 0.53 Å native component 1 matches REG-22 and query-local
`VOI-1`. Ten carrier regions in components 4, 5 and 13 meet the axis.
The native test alone leaves them qualified. The full geometric test
finds winding in only one component. At 1.4 Å no wet carrier meets
the axis. The geometric circuit at 0.53 Å touches 52 interior regions
and 52 patches. Both directions, including the closing station, give
consistent incidence in the expected void.

**Drawing a witness.** Five of the 84 region-to-patch chords on the
first DFN cycle collide. At 0.53 Å exclude all 36 blocked chords from
the proposal search and collapse consecutive coincident positions.
The remaining graph has 95 components instead of 89. Never use this
pruning to change DFND connectivity. A physical 66-segment walk
survives. After taking clear shortcuts that preserve signed count and
minimum clearance, eight segments give 42.584537 Å of travel with a
0.557875 Å limiting radius. The nine-segment widest route takes
38.980905 Å. Recheck both shortened curves on the original strict DFN.
No end-to-end tortuosity is defined for a closed circuit.

## The last passage

The [adjacent-probe study](../../devtools/benchlab/toroidal_threshold.py)
uses explicit nm and verifies the received binary64 values. Bracket
the geometric minimum by exact squared comparison. At
`0x1.a5809ce9405fap-4` nm there are 84 interior regions, 113 patches
and one winding component. At `0x1.a5809ce9405fbp-4` nm there are 84
interior regions, 112 patches and no winding. Both have one enclosed
component, no wet carriers meeting the axis and no blocked witness
chords. Both yield one public void. Compare multisets of atomic supports,
with one entry per local region or patch. The sole loss is the patch
on (195, 196, 226). These are the three limiting atoms of segment 5
(counting from one), 16.06036 Å along the geometric circuit. The
change in graph rank from 30 to 29 alone would not identify its role.
At the lower radius the whole circuit still traces on the strict DFN.

## Fixed points across the transition

**20 December 2026.** Keep the exact rational endpoints of segment
five of the saved nine-segment circuit. The independent checker
accepts the direct segment only below the threshold. It accepts all
other segments at both radii. Their reverse order gives a continuous
detour between the fixed points. The existing upper certificate
rules out winding at the larger radius.

The [public regression](../../tests/test_toroidal_threshold.py)
uses the frozen PDB and explicit nm probes with Python and Rust.
Both locate the two endpoints in one enclosed parent per query.
The minimum route goes from 3 to 43 region crossings when the patch
on atoms (195, 196, 226) disappears. Virtually removing this patch
at the lower radius also leaves a route with 43 crossings. Keep all
three results with the mesh. The winding decision uses the signed
search and the independent certificate.

## Replay and resources

Run sequentially from the checkout with one idle-priority CPU, single
native threads, a 2 GiB address space and 300 CPU seconds per stage.
The first experiment needs the pinned reference and PDB. Subsequent
experiments read the pinned preceding results in the case directory.
Use a build of the [Rust companion](../../devtools/benchlab/rust_clipping/README.md)
for the two native comparisons.

```bash
python -m devtools.benchlab.toroidal_circuit "$TMPDIR/circuit_v1.json.gz"
python -m devtools.benchlab.toroidal_dfn "$TMPDIR/circuit_dfn_v1.json.gz"
python -m devtools.benchlab.toroidal_threshold "$TMPDIR/threshold_v1.json.gz"
python -m devtools.benchlab.route_view torus "$TMPDIR/torus.html"
```

Ixtlilton, `MolI_dev@3.14`. The first native attempt found no installed
companion. Built an offline, locked, single-job wheel from the checkout
using Rust 1.100.0 in task scratch and loaded only for the checks.
Extension SHA-256 `9ea8661229c7078ccfa992d6b0a2ad78220860523622714c1245c766a30477e0`.
The earlier [shared study](../shared_development_data.md#dfnd-comparison-checkpoint)
remains unchanged. All new retained inputs and results are versioned.

| Stage | Elapsed s | User s | System s | Peak RSS KiB |
| --- | ---: | ---: | ---: | ---: |
| Geometry and coverage | 34.28 | 32.35 | 0.27 | 157488 |
| Two native backend pairs, anchors and trace | 29.70 | 28.61 | 0.45 | 377432 |
| Filter, two adjacent probes on both backends and traces | 20.96 | 20.44 | 0.42 | 368928 |

In a notebook at the source root run `from devtools.benchlab.route_view import scene`
then `view = scene('torus')` and display `view`. Close with `view.close()`.
The addon draws the closed path without interpolation. Headless Chrome
with software WebGL rendered the capture. The local exporter and browser
bundle version warning remains visible as in the [helix](helical_corridor.md).
The viewer also reported that optional beartype checks were unavailable.

All 185 focused checks passed in 87.84 s elapsed with 534420 KiB peak
RSS. Coverage includes the new searches, adjacent-probe Python replay,
the earlier corridors, visualization, reference controls, attribution,
documentation and reporting. Ruff, targeted mypy and both development
indexes passed. Single-worker strict Sphinx with cached offline Conda
extensions took 57.65 s. The six downloads and the capture matched
their sources. Executing the reader on just its five downloads reproduced
the text and figure exactly. The [normal validation cycle](../forgejo_receiving_2026_11_20.md)
retains full-suite, distribution and platform qualification.

## Next control

**Update, 14 December 2026.** The [connected section study](transverse_apertures.md)
completes the straight and bent controls below. The bend has additional
patches even though every tested plane meets the route once.

Return to the four-ring tube for a transverse section with known center,
normal and spacing. Check connected aperture area, centroid and widths
against the independent geometry. Vary tangent scale and sample spacing
before transferring to the bend where planes can recross the route.
Keep wall areas, branch junctions, unknown axes, unequal radii and
public route delivery open. A change in winding with preserved ownership
is a candidate event for future multiscale work.
