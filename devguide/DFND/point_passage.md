# Which crossings can a probe bypass?

**19 December 2026 · [Step 3](wet_feature_delivery.md#3-distinguish-opening-passage-and-confinement)
· [#180](https://git.uibcdf.org/MolI/topomt/issues/180).** Start at
`1dfd8b45`. Use the [route tests](feature_and_motif_development_plan.md)
and the [finite passage contract](boundary_passage.md).

## Protocol before the cut experiment

* Keep the original [four-lane protocol](../../docs/content/benchlab/synthetic/simple_cubic_lattice/lanes_protocol.md)
  and its frozen results. Use the 27 sites with probe 1.875 Å. Fix both
  window centers at (−5, 2.5, 2.5) and (5, 2.5, 2.5) Å. Identify their
  entire incident region sets, original physical openings and public
  parent in the captured strict query. Do not use the ocean for travel.
* At x = 0 take every internal free face patch in each of the four
  closed squares, indexed by the signs of y and z. Verify that no wet
  carrier straddles this plane and that every crossing between halves
  belongs to one square. Opposite diagonals require the crossings on
  their overlaps. Preserve parallel transitions. Do not delete regions.
* For each of the 16 closure patterns, test a virtual graph cut with
  the endpoints unchanged. Expect connectivity for 15 patterns, with
  each surviving route crossing an unblocked lane. The complete cut
  must separate the endpoints and their reachable openings. Check both
  directions and the unmodified graph after the last trial. Also test a
  partial closure within a single lane. A single transition and a whole
  lane are different experimental units.
* Independently check the stored paths against all atoms. A path through
  one remaining lane proves a bypass. For the complete cut any path must
  cross x = 0 and the plane contains no fifth lane. Agreement applies to
  this fixed pair and this section. The graph alone proves neither the
  geometric completeness of a supplied section nor a new physical wall.
* Check strict support, endpoint ambiguity, a previously disconnected
  pair, unknown or unavailable positions, enclosed positions, filters,
  units and attribution. Use Python and the optional Rust backend. Keep
  every job serial with one idle-priority CPU, one numerical thread,
  4 GiB address space and 120 CPU seconds within 135 seconds elapsed.
  Preserve the public classification. Pause on a scientific discrepancy.

## Transfer to the matched side arms

After the lattice, keep the fixed west and east anchors of the
[four existing gate states](../../docs/content/benchlab/synthetic/channel_with_blind_side_arm/index.md).
Test a hypothetical blockage of the direct passage at x = 0 below
the separating plane y = 2.5 Å. The independent gate plane has windows
only at the supplied gate sites. The side corridor should give a
bypass only when both gates are open. Check the full detour and the
direct path with the independent all-atom segment checker.

Some cells may straddle the proposed section. For a conservative
positive test, isolate every wet carrier of the channel whose x range
contains zero and whose minimum y is strictly below the gate plane.
Block all internal crossings incident on these regions. Check that
the endpoints remain outside those carriers. A surviving route avoids
the entire direct section. Disconnection under this larger removal
alone cannot establish physical necessity. Use the independent
section geometry to interpret any negative result. Leave an
inconclusive test explicit if the removal also isolates the bypass.

## Reading the trial

[Public example](../../docs/content/user/reading_topography.md#can-the-probe-go-around-a-blockage)
· [implementation](../../topomt/dfnd/point_passage.py)
· [replay](../../tests/test_point_passage.py)

Call `topography.get_point_passage(start, end)` on a captured
`shared_faces` result. Keep frame, probe, mesh and result keys.
Locate both centers with the same all-atom test used by the access
profile. Keep the full incident sets even at a hull edge or diagonal.
A hidden component remains a physical owner. If either point has no
owner, inspect its fit, hull and reason (`unassigned`). Different
owners give `separate`. Neither case supports a cut trial.

Select internal `blocked_patch_ids` or `blocked_seam_ids` from the same
query. A patch on a crossed diagonal can participate in several seams.
A seam ID selects one overlap. Reject hull patches, other components
and any removal using an incident endpoint patch. Form the union of
the requested removals before reducing parallel crossings. Retain all
regions and original IDs. The algorithm uses a multi-source breadth-first
search on the undirected graph. No walk travels via an exterior node.
Graph work is linear in nodes and crossings apart from ordering the
reported sets. Both compiled and Python trials use this same search.
The backend choice applies to position lookup.

* `connected` gives a minimum-hop witness, possibly a single region.
  Traversal order follows the route's region list. Each crossing keeps
  its original pair of regions in cell order and the corresponding
  patch IDs. Ties can select different witnesses on reversal.
* `cut` reports a lost connection. The two reachable sets need not
  exhaust the original parent. A removed crossing alone restores
  passage exactly when its ends belong to the two opposite reachable
  sets. Two serial cuts can leave no such crossing. This test does
  not optimize a cut set.
* The endpoint samples describe the baseline. The two trial reach
  records include only the remaining reachable patches of each
  original opening. Sharing an opening ID confers no shortcut.
  No public name, mouth, registry link, geometry or source query changes.

## Lattice results

All 16 fixed-endpoint decisions agree with the independent experiment
in both directions. The 48 regions of `PRC-1` receive 24 physical
openings. Each point touches two regions. The tested mesh gives two
ordinary crossings on each of two squares and four seam crossings on
each of the other two. The joint cut gives 24 regions and 12 openings
on each side. Each of the 12 crossings alone would restore passage.
There are four physical lanes, irrespective of that mesh count.

A separate control at 0.625 Å tests the same complete central cut
with one original opening. Both sides retain that ID. Their reachable
patch sets are disjoint and together exhaust the original opening.
This control concerns the central cut only. At this radius the four
quadrants do not define separate physical lanes.

| Only available lane (y,z) | Verified polyline (Å) | Minimum crossings |
| --- | ---: | ---: |
| `++` | 10 | 5 |
| `+-` | 20 | 6 |
| `-+` | 20 | 7 |
| `--` | 30 | 9 |

The checked polylines supply upper bounds on length. The hop search
does not trace those polylines. Even symmetric detours differ by one
hop. A separate SciPy search reconstructs the trial from raw patches
and seams and verifies both reachable sets and the hop optimum.
The geometric references establish physical passage independently.

A single warmed serial pass over 16 selections after DFND construction
on Ixtlilton took 418 ms with Python location and 382 ms with Rust
location (medians 25.7 and 23.8 ms per call). Timings include both
positions and the baseline. Treat these as local observations.

## Side-arm results and revision of the section

At 0.9375 Å, both west and east points have a passage in every
original query. The independent transverse section contains a left
window, a right window, both or neither. With the direct section
closed, a path must enter the side arm on the west and leave it on
the east. The gates lie strictly on opposite sides of x = 0.
One gate cannot do both jobs. A checked path through both gates is
sufficient when both exist.

The initial range test disconnected **all four** states. Even with
both gates open, it isolated 16 of 59 regions. This over-removal
could not test the predicted bypass. Keep this observation separate
from the refined analysis below. It was a choice of intervention.
The original DFND graphs have remained intact.

For spacing d = 2.5 Å, the solid column at (0,d) has atoms at
z = −d, 0 and d. At x = 0 and d/2 ≤ y ≤ d, the squared distance to
the closest column atom is at most d²/2 across the entire thickness,
strictly below the expanded radius squared. The only direct crossing
to check lies at x = 0 and y < d/2. Minimize y **on the intersection**
of each tetrahedron with x = 0 by evaluating on-plane vertices and
edge intersections. Isolate all channel regions of every carrier
meeting this lower section. This remains a conservative removal.
Use the gate proof above for negatives.

| Open gates | Parent regions | Isolated by first test | Selected by refined test | Reach from west / east after refined cut | Bypass |
| --- | ---: | ---: | ---: | ---: | --- |
| Left | 55 | 14 | 8 | 33 / 14 | No |
| Both | 59 | 16 | 8 | 51 / 51 | Yes |
| Neither | 36 | 12 | 10 | 12 / 14 | No |
| Right | 55 | 14 | 8 | 14 / 33 | No |

In the two-gate mesh the minimum increases from 17 to 24 crossings.
The direct and side polylines between the anchors measure 15 and
25 Å respectively. Python and Rust pass the four outcome checks.
The [blind control](../../docs/content/benchlab/synthetic/channel_with_blind_side_arm/index.md)
and [return control](../../docs/content/benchlab/synthetic/channel_with_rejoining_side_arm/index.md)
retain their original references. This test concerns a virtual
blockage. A measured change in a physical constriction requires a
separate comparison at the relevant probe sizes.

## Checks and remaining work

On Python 3.14 in `MolI_dev@3.14`, build the optional DFND companion
offline with the locked Cargo inputs in release mode and expose it
only to this run. Run the following groups sequentially with the
resource limits above. The five groups passed 26, 15, 31, 44 and 54
tests respectively (170 total). The side-arm group recomputed all
four original physical references. Pytest ran the public guide.

```bash
python -m pytest --noconftest --receptor=llm tests/test_point_passage.py tests/test_lattice_lanes.py
python -m pytest --noconftest --receptor=llm tests/test_side_arm_reference.py tests/test_side_arm_study.py
python -m pytest --noconftest --receptor=llm tests/test_reading_topography.py tests/test_feature_face_contacts.py tests/test_feature_depth_profile.py
python -m pytest --noconftest --receptor=llm tests/test_public_boundary_passage.py tests/test_boundary_passage.py
python -m pytest --noconftest --receptor=llm tests/test_comparative_findings.py tests/test_reporting_protocol.py tests/test_public_projection_audit.py tests/test_dfnd_documentation.py tests/test_center_volume_balance.py tests/test_probe_access_profile.py
```

Ruff, targeted mypy including the public query contracts, the offline
comparative and report indexes and serial Sphinx HTML with warnings
as errors passed. Sphinx used temporary links to locally installed
extensions with notebook execution off. Full-suite, installed-package,
platform matrix and remote CI evidence remain for a validation checkpoint.

## Changing the physical probe

**20 December 2026.** The [toroidal control](toroidal_circuit.md#fixed-points-across-the-transition)
keeps two centers connected after their direct segment closes. The
minimum route goes from 3 to 43 region crossings in the tested mesh. The
independent winding bound shows that the larger probe cannot
complete the original turn. The [asymmetric dumbbell](../../docs/content/benchlab/synthetic/asymmetric_dumbbell/index.md)
provides a complementary case. At 1.4 Å a verified ten-segment path
joins the two chamber centers via a detour. At 2.2 Å both points
remain free and belong to distinct enclosed volumes. Both backends
recover the pair's connectivity on the two systems.

On Ixtlilton 39 directed tests passed in 34.93 s with one CPU and
377028 KiB peak RSS. They cover the toroidal regressions, fixed-point
passage, independent loop checks, documentation examples and reporting.
The two new dumbbell profiles use the existing certificates and repeat
their fit and detour segment checks. Ruff, targeted mypy, both development
indexes and serial Sphinx HTML with warnings as errors also passed.

The selected passage controls pass. Keep any broader classification
criterion subject to the [acceptance rules](wet_feature_delivery.md#3-distinguish-opening-passage-and-confinement).
The next geometric experiment concerns [localizing motifs](spatial_characterization_itinerary.md#5-locate-and-review-motifs).
