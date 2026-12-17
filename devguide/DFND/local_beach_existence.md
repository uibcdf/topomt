# Does the probe body cross this shore from its wet neighbor?

**Step 2c · 17 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180)
and [#37](https://git.uibcdf.org/MolI/topomt/issues/37).** Baseline
`b450b64b`. Use the [strict contact definition](strict_contact_contract.md#body-reach-and-contact).
Keep local existence separate from [component coverage](component_shore_reach.md).

## Acceptance protocol

Read a captured `shared_faces` parent with a positive probe radius.
Call `topo.get_feature_local_beaches(feature_id)` for its wet–dry
polygons and incident local regions. Restrict the work by `piece_id`
from the face inventory and optionally `region_id`. Keep the original
mesh, query, frame, carriers, mapped atom IDs and radius. Use rational
nm for positions and bounds. Do not change registration, atom roles,
center connectivity or the historical `beach_pocket` estimate.

Follow the five [decision rules](shore_reach_bounds.md#what-the-decision-covers).
Use a normal cut and at most eight further cuts per power cell by
default, with an explicit budget of 0–16. For a positive decision check
the center against all expanded atoms and its region, a relative-interior
point of the shore and an interior point of its dry neighbor, both
strictly inside the probe. Check a threshold by exclusion plus a free
approach to a blocked limit at exactly the probe radius. Require the
wider lower bound of 65537/65536 times the probe radius for a gap.
Incomplete exclusion gives no negative verdict.

* On the [five sites](../../tests/test_shore_bounds.py), use units of
  1/16 nm. At atomic radius 5/2 check probes 7/2, 15/4 and 31/8 and
  both sides of 15/4 at distance 2⁻³⁰. Expect reach, equality and a
  gap at the first three, then reach and exclusion at the close pair.
  Compare sealed probes 9/2 and 5 at atomic radii 5/2 and 2. Their
  center sets agree, but only the latter reaches the polygon.
* Check both owners of the square bipyramid face and each half.
  Exhausting the initial cut on the far half must leave an unresolved
  result. Refinement must prove the gap. Check the near half and the
  full face for strict reach. Include stale support, an unsupported
  parent, an empty inventory, remapped atoms and alternative units.
* Replay the [four original profiles](shore_reach_bounds.md#frozen-passage-replay)
  on their fixed inputs. Expect 15/75 and 28/46 reached pairs in the
  groove at 1.4 and 2.2 Å, then 46/76 and 41/83 in the tube at 1.4
  and 1.2 Å. Expect all other pairs to have a gap. Check the polygon
  counts separately and retain the positive groove pair at interface
  17, region 33. A disagreement requires review with the maintainer.

Run serially with one low-priority CPU, one numerical thread, 4 GiB
address space, 120 CPU seconds and 135 elapsed seconds per process.
Compare the independent validator and native implementation without
importing the validator into the runtime.

## Implementation

[Read the parent](../../topomt/dfnd/feature_beaches.py) on the same
[contact inventory](../../topomt/dfnd/face_contacts.py) used to
identify the shore. Group requests by carrier to keep just one wet
partition at a time. Rebuild the full power cells, match all the
stored witnesses, and check their volume partition before selecting
the requested owners. Verify that each touched dry neighbor admits
no center. The returned `shores` keys are piece IDs within this mesh.
They differ from the native dry interface IDs used in the reference.
The `region_ids` in the header describe the parent. Only the requested
incident rows appear in each polygon's `regions`.

The [native calculation](../../topomt/dfnd/core/beach.py) implements
the [offset proof](shore_reach_bounds.md#how-to-prove-exclusion)
by clipping ordered facets on the exact atlas lattice. The developer
validator independently reconstructs its cells and intersects planes.
Both depend on the same proposed subdivision and assignments to test.
Agreement cannot detect a missing polygon outside this inventory.

Each clipping plane encloses the entire target neighborhood. Retain
the exact integer normal for the first cut. In later directions,
round the largest absolute coordinate to a scale of 2³² and recompute
the support. Bound the normal length upwards on a 2⁻⁸⁰ grid, preserving
an exact square root. A closest point may be on an edge of the
overlap. Project onto the polygon and move the candidate witnesses
toward the respective interiors. Check both strictly covered points
and the whole center displacement against the original obstacles.
Converting the endpoints to homogeneous integers once avoids repeated
rational divisions during the all-atom segment checks.

One placement proves positive reach. An unresolved cell blocks a
negative result even if another cell has a limiting witness. After
exclusion in all cells, one free approach proves equality. A gap needs
the wider bound everywhere. Other exclusions keep the original radius
as the lower bound. An empty shore table describes a selection with
no matching support. The [reader example](../../docs/content/user/reading_topography.md#can-the-probe-reach-beyond-a-blocked-face)
shows both polygon and region counts.

## Observations and cost

The five-site controls passed on Python and Rust graphs. The limiting
center on the axis is blocked at 15/4 in the specified units. The
probe 2⁻³⁰ below it has a strict placement and the probe 2⁻³⁰ above it
has a certified exclusion. The two sealed cases agree in center space
and give opposite answers for the body. On the split face each owner
reaches the full face somewhere, with reach on its near half and a
gap on the far half. The normal cut alone leaves the far half unresolved.

The following timings cover one call to the public method after
capture on the original molecular inputs using the Python backend,
`shared_faces` and `positive_area`. The tube uses the received argon
radii, one binary64 step above the original validator model. The
comparison used those same received radii in both methods.

| Case | Probe (Å) | Reached pairs | Gaps | Reached shores | Elapsed (s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Surface groove | 1.4 | 15 / 75 | 60 | 14 / 74 | 1.715 |
| Surface groove | 2.2 | 28 / 46 | 18 | 28 / 46 | 1.686 |
| Narrow dense tube | 1.4 | 46 / 76 | 30 | 46 / 76 | 6.829 |
| Narrow dense tube | 1.2 | 41 / 83 | 42 | 41 / 83 | 7.548 |

All **280 pairs** agreed individually with the reference. The
[tests](../../tests/test_feature_local_beaches.py) match the two
carriers, polygon coordinates and incident regions, check every
positive placement and compare the full decision table against
the reference digest. The groove at 1.4 Å includes two positive
rows for one polygon. These counts give no estimate of covered area.

On Ixtlilton in `MolI_dev@3.14` (Python 3.14.10) the four-profile
timing process peaked at 351092 KiB RSS including input reconstruction.
The earlier rational segment checks took 2.207, 2.217, 8.126 and
8.358 s in the same order. The exact integer variant recovered the
same decisions. Single measurements on a shared host do not predict
throughput on proteins.

## Reproduction

Run this reference replay once per profile from the checkout under
the limits above. The validator uses the received model. Relate the
answer to the public piece through its source carriers and polygon,
as in `test_passage_inventory`. Keep the reference digest tied to
these exact inputs and labels. Investigate any disagreement before
refreshing it.

```python
from hashlib import sha256
from devtools.benchlab.passage_banks import GROOVE, TUBE, _receive
from devtools.benchlab.shore_bounds import _bounded_reach
from topomt.dfnd.api import _topography_from_dfnd_result

case, radius = GROOVE, 1.4
model, data, _, _ = _receive(case, radius, 'python')
query = data.dfn.query.replace(dry_adjacency='positive_area')
raw = data.network.get_topography(query=query, backend='python', workers=1)
topo = _topography_from_dfnd_result(None, data.network, raw)
reference = {
    (r['dry_interface_id'], r['region_id']): r['status']
    for r in _bounded_reach(model, topo.dfnd)
}
print(sha256(str(sorted(reference.items())).encode()).hexdigest())
```

With the offline Rust companion available, 122 selected tests passed
in four serial invocations (38, 31, 36 and 17). The last group
covers the original 21 contact profiles.

```bash
python -m pytest --noconftest --receptor=llm tests/test_feature_local_beaches.py tests/test_shore_bounds.py tests/test_component_shore_reach.py
python -m pytest --noconftest --receptor=llm tests/test_reading_topography.py tests/test_feature_face_contacts.py tests/test_feature_depth_profile.py
python -m pytest --noconftest --receptor=llm tests/test_comparative_findings.py tests/test_reporting_protocol.py tests/test_public_projection_audit.py tests/test_dfnd_documentation.py tests/test_center_volume_balance.py
python -m pytest --noconftest --receptor=llm tests/test_face_contact_panel.py
```

The checkpoint also covers Ruff, targeted mypy, offline registers
and serial Sphinx HTML with warnings as errors and notebook execution
disabled. Full-suite, installed-package and platform checks remain
for the regular validation cycle. Continue with the [six-site remote
control](component_shore_reach.md#an-example-with-an-independent-answer)
before studying coverage from the rest of the component.
