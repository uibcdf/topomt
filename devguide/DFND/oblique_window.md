# Which checks are worth doing for lateral access?

**16 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180) ·
[Predictions fixed before measurement](oblique_window_protocol.md) ·
[Input](../evidence/dfnd_oblique_window_v1/input.json) ·
[Measured profiles](../evidence/dfnd_oblique_window_v1/results.json.gz)**

**Recommendation for review.** Keep the routine DFN and public families as
they are. For a requested study of a route, start with its physical
openings. Try a straight segment to existing patch witnesses in the selected
slab. A success establishes access. Where the decision matters, resolve
doubtful stretches with cuts and then connectivity. Missing a direction
or a turn leaves access unresolved. Reserve dense angular maps for questions
about orientation. They are expensive and can miss narrow passages.

## One test of the proposed distinction

A 92-atom lattice has west and east ends and a broad north window.
Measure the same 2.5 Å diagonal leg of a through-route at three probe
radii. The geometry predicts exactly where transverse access begins.
With the expanded radius $\rho$ in lattice steps the onset is
$s_*=\sqrt{2\rho^2-1}$ Å. The transversely open interval is
$(s_*,2.5]$ in Å. Allowing 0.50 Å of motion along the tangent moves
the onset earlier by 0.50 Å. This continuous claim follows from the
[window geometry and constructed paths](oblique_window_protocol.md#independent-geometry).

| Probe Å | North window span in x, Å | Length with in-plane access, Å | Length with slab access, Å | Stations with access, plane / slab |
| ---: | ---: | ---: | ---: | ---: |
| 0.937500 | 5.67783 | 1.77113 | 2.27113 | 7 / 11 |
| 1.093750 | 5.32369 | 1.62948 | 2.12948 | 6 / 10 |
| 1.171875 | 5.15886 | 1.56354 | 2.06354 | 5 / 9 |

The [study](../../devtools/benchlab/oblique_window.py) checks 12 oblique
and two terminal stations per radius. The native strict Python query and
independent topology agree on one wet component and three openings at
each radius. All 62 node and ten hull-face witnesses per radius match.
The existing public result is a `Channel` with three mouths under the
topological family rule. West and east are terminals of this route only.

The independent planar and spatial checks and the analytic predictions
agree in all **42 planes and 42 slabs**. The carrier ranges retain the
north opening at all 36 oblique stations. The actual free patch meets
only 18 planes. Straight targeting reaches all 18, including the three
horizontal tangencies missed at $z=0$. The two terminal controls per
radius reach their own end in the slab only.

## Cost and evidence for a simpler choice

For the 36 diagonal observations there are 30 verified instances of
access within the slab. Every slab study below also reached all six
terminal controls, counted separately. The two directed slab searches
are exploratory follow-ups after inspecting the grids.

| Search within the slab | Lateral accesses found | Verified accesses missed | Extra time per radius, 14 stations |
| --- | ---: | ---: | ---: |
| Existing patch witnesses | 24 | 6 | 14–16 ms |
| Central plane, both slab faces and patch witnesses | 30 | 0 | 99–101 ms |
| 2048 sampled directions per station | 13 | 17 | 715–753 ms |

For a connected opening, its projection onto the normal is an interval.
If neither slab face intersects it, a single witness decides whether
the opening lies entirely inside or entirely outside. This explains
the [two-face test](../../devtools/benchlab/section_openings.py).
It establishes presence anywhere in the slab. On the [offset fork](section_openings.md)
the 0.50 Å half-width slab centered at the second junction meets both
side openings. Only the south opening is in the station's connected
piece. The north wall still spans the slab since
$0.50^2+1.25^2<2.1875^2$ in Å². Even a reachable exit can lead through
a narrow side arm. It takes more evidence to call a passage percolating.

**What changes the decision?** At a probe radius of 1.09375 Å, stations
at 0.750 and 0.875 Å have identical sampled summaries on the fine grid,
including 22 exits each, yet only the latter has in-plane access.
The 512-direction grid finds lateral access in just five of the 30
slab positives. The [angular moments](angular_access.md) can describe
a known exit. At a wet station the blocked rays are the complement of
the open rays. On a uniform sphere every nonconstant harmonic of the
two unnormalized maps sums to zero. The blocked map alone adds no
independent information about which dry component forms the wall.

## What carries over to dry components?

Measure actual shared faces with `dry_adjacency='positive_area'` on the
same mesh. For every [shore](strict_contact_contract.md) orient the
polygon area vector from the dry tetrahedron towards the wet carrier.
Keep the blocked hull separate. Check exact vector closure and recover
each bank's tetrahedral volume by the divergence theorem. Compute angular
moments on the shore normals with polygon area weights.

| Dry support | Cells | Shore pieces | Shore area, Å² | Sum of oriented area vectors, Å² |
| --- | ---: | ---: | ---: | --- |
| South | 108 | 32 | 106.066 | (0, 75, 0) |
| Northwest | 28 | 16 | 53.033 | (18.75, −18.75, 0) |
| Northeast | 28 | 18 | 53.033 | (−18.75, −18.75, 0) |

The two smaller banks have equal areas and the same moment magnitudes
$(0.5,0.25,0.44634)$. Their signed vectors distinguish their orientations
despite differing subdivisions. All three supports and their measurements
remain fixed across these radii while wet access changes. Such orientation
data could help compare opposing banks. They describe the mesh boundary.
They supply neither atomic contact area nor a test for a convex feature.
A different valid triangulation can change the dry carriers.

## Reproduction and limits

Use fresh scratch `$T`, one low-priority CPU and one thread per numerical
library. The [tests](../../tests/test_oblique_window.py) replay the
geometry, both slab searches, the fork and the dry measurements.
The [direction checks](../../devtools/benchlab/window_directions.py)
reuse minimum squared distances to finite segments across these equal
atomic radii. All 92,160 decisions agree with separate strict ray tests.
The two grids are samples. Preserve a missed direction as unknown.

```bash
python -m devtools.benchlab.oblique_window "$T/results.json.gz"
python -m pytest --receptor=llm tests/test_oblique_window.py
```

On Ixtlilton the full offline study including reference work took 55.35 s
and peaked at 185332 KiB RSS. For the separate cost comparison, warm up
`native_data` once. For each model take the median of three single-worker
runs, rotating the order of the three searches. Time the strict `auto`
build separately. Call `slab_trials` with `patches_only=True` and `False`
on the received DFN. Include input matching, setup and segment tests.
Ownership is known from the target patch. For the grid count
`Station.shoot` crossings in the slab over `_directions(32)` without
recovering opening IDs. Exclude replay checks and independent verification.

| Probe Å | Strict build ms | Existing points ms | With cuts ms | Grid ms |
| ---: | ---: | ---: | ---: | ---: |
| 0.937500 | 274.6 | 15.4 | 99.4 | 752.6 |
| 1.093750 | 287.2 | 14.2 | 100.6 | 737.6 |
| 1.171875 | 300.8 | 15.7 | 101.3 | 714.9 |

These are local measurements on one small system. No cost estimate for
a protein or trajectory follows. The 76 focused tests cover this case,
section targeting, angular controls, DFND contacts and report consistency.
Full-suite and installation checks remain with the [normal checkpoint](../forgejo_receiving_2026_11_20.md).

**Decision still open.** A sustained verified barrier supports local
confinement. Broad lateral access sustained over position and probe
size is evidence for exposed transit. Report mixed and unresolved
stretches separately. This experiment supplies no universal cutoff for
width or persistence. Review how much evidence is worth requesting
before adding any default work or changing `Topography`.
