# Sweep of selected probe bodies inside the hull

**18 December 2026 · Step 2c · [#180](https://git.uibcdf.org/MolI/topomt/issues/180)
and [#37](https://git.uibcdf.org/MolI/topomt/issues/37).** Baseline
`e74cb555`. Extend the [past-beach study](feature_past_beach_volume.md)
to all solid cells on the same mesh. Follow the
[wet delivery plan](wet_feature_delivery.md#2c-measure-body-reach-on-demand).

## Acceptance protocol

* Keep the original six-carbon PDB and positive-radius `shared_faces`
  query with `positive_area` dry adjacency. Recheck the ideal predictions
  against the actual received coordinates, radii and probe as rationals.
  Do this before using numerical volume bounds. Keep the exact decimal
  threshold separate. Preserve the earlier local-capacity record.
* At 1.00 Å require a single connected component and no shared volume.
  At 1.40 Å require two separate center components and positive shared
  volume inside B. At 1.60 Å require two components with zero shared
  volume. Use 1.60 Å as a supplementary control outside the 21 profiles.
  Check both graph backends, local and global ownership and arithmetic.
* Require the full union to contain the selected center volume and
  fit inside the hull. Retain the dry subtotal even when zero.
  Check a mixed mesh including a dry cell with no shore. Use all targets
  even for one parent. Require compatibility with the separate past-beach
  reader. Check union, overlap and exclusive measures against a known
  lens and count a triple overlap only once.
* Check explicit and missed width requests, nondefault units, rejected
  inputs, source identity, credit and reader examples. Preserve all
  existing assignments and connections. Stop on scientific conflict.
  This is an enclosure study. It sets no universal accuracy threshold
  for these volumes.

## Public measurement

Use [the reader example](../../docs/content/user/reading_topography.md#can-two-disconnected-pockets-reach-the-same-place)
or [the method chapter](../../docs/content/dfnd/measurements.md#probe-body-volume-inside-the-hull).
`topo.get_swept_volume(feature_ids)` selects one or more registered
strict wet parents at the captured probe radius. Accept a single ID or
a nonempty list, tuple or set of distinct IDs. Check the query, mesh,
finite components, source regions and physical openings, including any
registered mouths. Require a positive probe and a verified partition
of the closed hull of the atom centers. A parent can be sealed. No
centers come from the ocean or an unselected component.

For each owner $i$, let $C_i$ be its admissible center set and
$S_i=H\cap\bigcup_{x\in C_i} B^\circ(x,p)$. Report the following volumes
on the same target, including when the target contains no selected center.

| Key | Set measured |
| --- | --- |
| `total` | Entire geometric target |
| `center` | Union of the $C_i$ |
| `union` | $U=\bigcup_i S_i$ |
| `overlap` | $M=\{y:\sum_i 1_{S_i}(y)\ge 2\}$ |
| `by_feature[i]` | Individual $C_i$, $S_i$, $S_i\setminus M$ and $S_i\cap M$ as `center`, `swept`, `exclusive` and `overlap` |

Each result has the full hull, the two target classes `wet` and
`dry`, and `cells` indexed by the original solid rows. A flat row
can participate in seam construction but contributes no volume.
`cells[tid]['region_ids']` records all regions there, including other
parents. `owners[fid]['sources']` maps this selection's source regions
to carrier IDs and atom indices. Changing the selection changes
exclusivity. The detection, passage graph, parents and atomic roles
remain intact. The reader credits component analysis once on completion.

## Accounting and numerical contract

The [reader](../../topomt/dfnd/swept_volume.py) reuses the source
partitions and candidate screening from [past-beach](feature_past_beach_volume.md).
It integrates [center volumes](feature_center_volume.md) on the same
labeled power cells. Siblings share one center integral. Their sweeps
remain separate when they belong to different parents. A center always
lies inside its own probe. Use the center lower bound to strengthen
each sweep and the sum over distinct regions to strengthen the union.
The center volume alone says nothing about exclusivity.

The [integrator](../../topomt/dfnd/core/dry_sweep.py) uses one partition
per target. On each leaf it bounds the fraction $u$ covered by the union,
$a_i$ covered by one owner, and $b_i$ by the union of all other owners.
Compute outward bounds for $m_i=a_i+b_i-u$, capped by both $a_i$ and
$b_i$. Intersect the two expressions $u-b_i$ and $a_i-m_i$ for the
exclusive fraction. For two owners both $m_i$ equal the common
fraction and $u=a_1+a_2-m_1$. For arbitrary multiplicity,

$$\max_i m_i \le |M\cap L|/|L| \le \min(u,\tfrac12\sum_i m_i)$$

on leaf $L$. Each shared point contributes at least twice to the
right-hand sum. Triple coverage makes half that sum an upper bound.
The direct union and the target definition of $M$ count each point
once. A single owner has zero overlap. Test a unit-ball lens with
center separation 1 (union $9\pi/4$, overlap $5\pi/12$, each exclusive
part $11\pi/12$) and three owners covering one entire target.

Sum rational endpoints in nm³ before rounding each output outward.
Default `depth=9`, `source_depth=0`. An optional `max_width` tests
each record independently after integration. It never requests extra
work. A missed width returns `unresolved` with the interval and no
point estimate. An interval spanning zero and positive values leaves
coverage undecided, including when a width passes. With no width only
exact records have a point value. The calculation is optional. Cost
grows with the number of selected parents, target cells, candidate
sources and depth. Per-cell output includes every selected owner.

## Six-atom results

The [tests](../../tests/test_swept_volume.py) recheck the
[geometric predictions](wet_feature_delivery.md#2c-measure-body-reach-on-demand)
using the actual binary coordinates, radii and probe as fractions.
At 1.00 Å the segment between $(\pm4,0,1.98)$ clears all atoms.
At 1.40 Å the two interior placements in B and their reflections
in D give positive-volume intersections. At 1.60 Å the central
obstacles keep the two sweeps disjoint. The exact threshold
$511/340$ Å is an identity for the ideal decimal model. These
computations do not resolve that equality with rounded probes.

The hull measures about 85.3333 Å³ and all four targets are wet.
The table rounds intervals outward in Å³. Times are individual
wall times for the public reader on a captured Python graph with
one worker, excluding detection. The process peaked at 287,752 KiB.
These single runs document the cost of reproducing the study.

| Probe (Å) | Depth | Center (Å³, approx.) | Union (Å³) | Overlap (Å³) | Leaves | Seconds |
| --- | --- | --- | --- | --- | --- | --- |
| 1.00 | 9 | 43.119 | [61.7557, 83.0180] | [0, 0] | 1,748 | 4.097 |
| 1.40 | 6 | 31.977 | [52.5950, 73.1639] | [0, 0.43382] | 248 | 0.567 |
| 1.40 | 9 | 31.977 | [66.1330, 72.2501] | [0.00094, 0.10937] | 1,016 | 1.141 |
| 1.40 | 12 | 31.977 | [67.7780, 71.8435] | [0.05053, 0.07978] | 3,782 | 3.131 |
| 1.60 | 9 | 26.625 | [65.3560, 70.2858] | [0, 0] | 884 | 1.009 |

At depth 12, B and D each contribute [0.02526, 0.03989] Å³
of shared volume. The two other cells contribute zero. The 0.03 Å³
width used in the guide passes for overlap and fails for the union.
At 1.00 Å the single parent's zero overlap follows from selection.
At 1.60 Å it is a geometric result for two separate parents.

The [four-ball control](fixed_space_pose_study.md#does-a-partition-in-space-identify-the-pocket)
compares the two-parent sweep with the spatial placement of a fixed
pose. Independent inclusions and exclusions give 75% reach at 1.40 Å
and 50% at 1.60 Å. The public reader above reports the probe sweep
without any pose input. The separate [pose experiment](pose_reach_study.md#results)
intersects the sweeps with a supplied union of balls and checks the
shared and exclusive portions against independent lens volumes.

## Checks and handoff

* Python and Rust supply the same gate decisions at depth 6 for
  1.00 and 1.60 Å and depth 9 for 1.40 Å. The volume reader itself
  uses the common Python integration code.
* The sealed ring checks the dry subtotal at depth 7 and source
  depth 1 against the past-beach reader at the same limits. The cell
  across the edge alone contributes at least 5/432 nm³.
* The [three bipyramid tilings](strict_contact_contract.md#what-survives-retriangulation)
  at depth 7 and source depth 1 give compatible center, union and
  shared intervals on the same 16/3 nm³ hull, on both graph backends.
  There are two, one and zero dry cells respectively. The dry
  subtotal is positive on the first two and zero on the third.
  Compatible intervals establish no exact equality of estimates.
* The lens, triple coverage, a sealed void, single selection with
  an unselected wet carrier, width and unit checks, renaming, lost
  support, optional credit and the executable guide pass.

The next [step 2c task](wet_feature_delivery.md#2c-measure-body-reach-on-demand)
is whole-feature shore area. Keep precision of full sweeps on large
meshes open. The passage tests here concern existing reference surveys,
face coverage and dry measurements. They do not qualify a full wet and
dry sweep on the groove or tube.

## Reproduction

Use the captured-model fixtures in the [test file](../../tests/test_swept_volume.py).
For the table use `_result(radius)`, `_parents(topo)` and the indicated
target depth with default source depth. Convert both endpoints to Å³.
The reader timing starts after graph construction. Use a single worker
and thread, including numerical libraries and Rayon. The local run used
idle priority on one CPU, 4 GiB virtual memory, 120 CPU seconds and
135 seconds elapsed per check in `MolI_dev@3.14` with the locked offline
Rust companion. The five selections passed 36, 31, 34, 35 and 36 tests.

```bash
python -m pytest --noconftest --receptor=llm tests/test_swept_volume.py tests/test_feature_center_volume.py
python -m pytest --noconftest --receptor=llm tests/test_reading_topography.py tests/test_feature_face_contacts.py tests/test_feature_depth_profile.py
python -m pytest --noconftest --receptor=llm tests/test_feature_past_beach_volume.py tests/test_feature_dry_sweep.py tests/test_passage_sweep.py tests/test_swept_component.py -k 'not frozen and not refined'
python -m pytest --noconftest --receptor=llm tests/test_passage_sweep.py tests/test_dfnd_contact_controls.py tests/test_dfnd_shared_faces.py tests/test_feature_shore_areas.py -k 'complete_passage or diagonal or tilings or missing_interior_face or test_feature_shore_areas'
python -m pytest --noconftest --receptor=llm tests/test_comparative_findings.py tests/test_reporting_protocol.py tests/test_public_projection_audit.py tests/test_dfnd_documentation.py tests/test_center_volume_balance.py
```

Ruff, targeted mypy, the Topography typing contract and the serial
warnings-as-errors HTML build passed. The build borrowed missing
Sphinx packages via temporary links to the local Python 3.14
`topomt-dev` installation. Retire the task directory with the companion,
links, caches and generated site after checking the site. Leave full
suite, notebook reruns, installed-package and platform evidence for
the regular validation checkpoint.
