# Probe reach from a finite component

**Step 2c · 17 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180)
and [#37](https://git.uibcdf.org/MolI/topomt/issues/37).** Baseline
`fdc84e9e`. This extends the [local test](local_beach_existence.md)
to the [other wet carriers of the same parent](component_shore_reach.md).

## Acceptance protocol

Read a registered `shared_faces` parent at its original positive probe
radius. `topo.get_feature_shore_reach(feature_id, piece_id=...)` selects
an incident polygon by its face inventory ID. Omitting the ID selects
every incident shore. Preserve every incident region's local result.
Check all other eligible sources within the same finite component for
the remote decision. Stop at a positive witness for existence. A
negative requires a bound covering every eligible source. Never traverse
the exterior. Return no remote decision if no other carrier exists.

Keep the [five statuses and precision rules](shore_reach_bounds.md#what-the-decision-covers).
Use two initial support planes for remote sources and up to eight more
per power cell by default, with an allowed range of 0–16. The same
option controls local refinement. Report exact rational nm witnesses
with mesh, query, source atoms and region IDs. Separate a shared patch
witness from two independent positive placements. Failure to find such
a witness leaves overlap unresolved.

* Replay the [six-site control](component_shore_reach.md#an-example-with-an-independent-answer).
  At 1/2 nm recover a local gap and a remote placement across 024.
  Keeping every expanded ball fixed, require both gaps at 1/16 nm.
  Test single-carrier absence, sealed reach, two parents sharing the
  same carriers, invalid support, alternative units and both graph
  backends. Check that a missing proof cannot become an exclusion.
* Use the exact four [received models](component_shore_reach.md#results-on-the-frozen-passages).
  Match all 280 earlier incident decisions, the 22 additional
  polygon IDs and the four disjoint counts for each query.
  Verify every remote placement and require shared witnesses for all
  [127 dual positives](swept_union.md#results-on-frozen-inputs). Check
  both free centers in distinct source interiors, a shared point in
  the polygon interior and one in the dry interior, both strictly
  inside both probes. Do not infer an area or a volume.
* Work serially on Ixtlilton with one low-priority CPU and one numerical
  thread, 4 GiB address space, 120 CPU seconds and 135 elapsed seconds
  per process. Split replays where needed. Stop for scientific review
  on disagreement. Keep the reference validator outside the package.

## What the reader checks

Use the [worked example](../../docs/content/user/reading_topography.md#what-changes-if-the-center-moves-through-the-whole-pocket)
for a groove. The [implementation](../../topomt/dfnd/feature_beaches.py)
uses the original face inventory, component membership, region anchors
and molecular radii. It rebuilds finite connectivity from patches and
seams and checks the witnesses on the local power partitions. Include
all siblings in this check, even if another parent owns some. Reuse
each partition within the call. No extra work runs during detection.

For each incident polygon, `regions` holds the unchanged local answers.
The local group contains all regions of this parent in its wet neighbor.
The remote group contains all its regions in other wet tetrahedra.
`sources` identifies their carriers and support atoms. A successful
remote search reports one placement. Additional sources can exist.
The [decision procedure](../../topomt/dfnd/core/beach.py) tests both
sides of the polygon plane for remote centers. It perturbs a candidate
toward a vertex of its source tetrahedron and then toward its interior,
checking the full displacement against every expanded atom.

For the union, a hit wins. Otherwise an unresolved source leaves the
answer open. After excluding strict reach everywhere, keep a limiting
approach at equality when available, then distinguish an exclusion at
the radius from a proved gap beyond it. No remote source gives `None`
for both `remote` and `overlap`. A local or remote exclusion rules out
shared coverage on this polygon alone.

The [overlap search](../../topomt/dfnd/core/shore_reach.py) tries the
first two placements and then additional free positions along chords.
On the segment joining two covered polygon points, the difference of
squared distances to the centers is affine. Test an endpoint or its zero
crossing. Move both centers into their own carrier interiors and check
the displacements again. Require a common point inside the polygon and
one inside its dry neighbor, each strictly inside both probes. Rational
nm strings preserve both placements. This proves a patch and a volume
of positive measure by continuity. It supplies no quantitative bound
on their extent. Failure to find a common placement pair leaves overlap
unresolved.

## Filtering remote sources

Reuse an outer bound per region as in the [sweep study](swept_union.md#bound-the-possible-centers).
For any linear support direction, cut the power cell by a halfspace
through a free point. Increasing power in the retained half leads to a
free clipped vertex with the same owner. That vertex is an original
vertex or lies on an original edge with a free segment to an endpoint.
Starting at each free vertex, test all vertex chords, including all
edges. Bracket the first contact up to the power minimum with 40
bisections. Include tangencies. The blocked endpoints and original free
vertices bound the region from outside. The free endpoints supply
additional trial positions.

Reject a source only at a proved separation of at least
$p(1+2^{-16})$, with the molecular model and probe fixed. First use
axis-aligned boxes. Next try up to eight separating directions on the
two convex hulls. In atlas coordinates multiply positions by $2^{40}$
and round down. The error in a difference of coordinates is less than
one lattice step per axis. Subtract $\sum_i |n_i|$ from the projected
gap for the integer direction $n$ before comparing the positive lower
bound with the scaled offset times $\|n\|$. If neither filter
succeeds, use the full power-cell test. Search directions affect cost
alone. The reach refinement budget is separate from these filters.

## Results on the received models

The [six-site control](component_shore_reach.md#an-example-with-an-independent-answer)
gave the two predicted answers on Python and Rust graphs. With the
smaller body and no additional cuts, the local gap persists and the
remote decision is unresolved. The default budget proves the remote gap.
The split control keeps the two parents separate even when they share
both wet tetrahedra.

The four queries below use `shared_faces` and `positive_area` with
the [received radii](shore_reach_bounds.md#frozen-passage-replay) in
both calculations. The tube's argon radius differs from the original
ball model by one binary64 step. Counts refer to polygons within a
query. The first four count columns partition its inventory.

| System | Probe (Å) | Local only | Remote only | Both | Neither | Reached / total | Elapsed (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Surface groove | 1.4 | 1 | 8 | 13 | 52 | 22 / 74 | 4.964 |
| Surface groove | 2.2 | 1 | 2 | 27 | 16 | 30 / 46 | 4.359 |
| Narrow dense tube | 1.4 | 0 | 6 | 46 | 24 | 52 / 76 | 23.632 |
| Narrow dense tube | 1.2 | 0 | 6 | 41 | 36 | 47 / 83 | 29.456 |

One groove polygon has two local owners. The **280** incident decisions
therefore cover **279** polygon observations. All 129 locally reached
polygons persist. The additional **22** match the reference by identity.
All **127** polygons reached from both groups have strict shared
witnesses. All misses here have a proved gap. These observations
concern the supplied support. They cannot establish completeness on
a new mesh or the fraction covered on any one polygon.

Times measure one public call per profile after Python graph capture on
Ixtlilton in `MolI_dev@3.14` (Python 3.14.10), including diagnostic
timers. Peak RSS including model preparation was 340476 KiB for the
groove process and 338588 KiB for the tube process. For the 1.4 Å
groove, carrier boxes alone required 1242 detailed remote region tests
(19.320 s). Region boxes reduced this to 634 (14.023 s), and projection
to 35 (4.964 s). Single samples on a shared machine give no estimate of
performance on proteins. Keep this analysis optional.

## Reproduction and scope

The [regressions](../../tests/test_feature_shore_reach.py) rerun the
independent component calculation on the six-site control. For the
four passage profiles they use the [archived decisions and interface
IDs](component_shore_reach.md#results-on-the-frozen-passages) and
[local digests](local_beach_existence.md#reproduction). They match
the carrier pair and exact polygon before comparing. The reference
geometry routines check every reported remote placement and every
shared pair anew, including strict clearance, source interiors and
common target points. The passage tests do not recompute the full
reference exclusion search. For a fresh replay follow the
[component study](component_shore_reach.md) and the
[union controls](swept_union.md#controls-and-replay).

With the offline Rust companion available, **119** selected source
tests passed in five serial groups (12, 2, 38, 31 and 36).

```bash
python -m pytest --noconftest --receptor=llm tests/test_feature_shore_reach.py -k 'not tube'
python -m pytest --noconftest --receptor=llm tests/test_feature_shore_reach.py -k tube
python -m pytest --noconftest --receptor=llm tests/test_feature_local_beaches.py tests/test_shore_bounds.py tests/test_component_shore_reach.py
python -m pytest --noconftest --receptor=llm tests/test_reading_topography.py tests/test_feature_face_contacts.py tests/test_feature_depth_profile.py
python -m pytest --noconftest --receptor=llm tests/test_comparative_findings.py tests/test_reporting_protocol.py tests/test_public_projection_audit.py tests/test_dfnd_documentation.py tests/test_center_volume_balance.py
```

Ruff, targeted mypy, the typed reader examples, offline registers
and serial Sphinx HTML with warnings as errors passed. The build
used local documentation extensions via a temporary path with
notebook execution disabled. Full-suite, installed-artifact and
platform checks remain for the regular validation cycle.

Continue [step 2c](wet_feature_delivery.md#2c-measure-body-reach-on-demand)
with quantitative area on the two reference polygons. Keep body
reach distinct from a center passage, an opening and atom contact.
