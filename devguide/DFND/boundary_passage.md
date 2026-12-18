# Can a probe cross between two selected parts of the boundary?

**18 December 2026 · [Step 3](wet_feature_delivery.md#3-distinguish-opening-passage-and-confinement)
· [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**
Start at `5985e364`. Apply the [passage decision](taxonomy_architecture_decision.md#passage-and-confinement)
and reuse the [BenchLab query](../../devtools/benchlab/boundary_passage.py).

## Protocol fixed before the public implementation

* On the [thin tube](../../docs/content/benchlab/synthetic/thin_tube_r35/index.md),
  define the lower and upper ends by triangles with all three source
  atoms in 0–6 or 35–41 respectively. All remaining hull triangles
  form the lateral boundary. Check against the original independent
  planes, opening classes, exact axial endpoints and full molecular
  input at 0.4, 0.7, 1.4 and 1.7 Å. The first three cuts have a clear
  axis. Expect two additional side openings only at 0.4 Å. At 1.7 Å
  both ends lose fit while the midpoint remains free and enclosed.
* At 0.4 Å test the line from the axis to each saved lateral opening
  point at the same height. Check the full segment against every
  inflated atom. Compare with the frozen radial tests at the origin.
  A failed segment leaves alternative routes open. A successful one
  establishes a local path only at its own section.
* On the [cubic lattice](../../docs/content/benchlab/synthetic/simple_cubic_lattice/index.md)
  test opposite sides on all three axes and all five original radii.
  At the smallest probe one opening spans both sides. Keep unselected
  parts of that opening separate from additional openings. Reuse the
  exact line counts and independent partition from the original study.
* On the [six-atom gates](../../docs/content/benchlab/synthetic/separated_gates/index.md)
  test connected and separate endpoints, two independent ways across
  the same pair of triangles, and disjoint patches of a single face.
  Never join components through the ocean. Reject overlapping selected
  patches and invalid support. Verify filters, renaming, attribution,
  units, source indices and backend agreement. Stop for discussion
  on a scientific discrepancy. Preserve all defaults and promotions.
* Use single-worker Python and a temporary offline Rust build. Limit
  each job to one idle-priority CPU, one numerical thread, 4 GiB
  address space, 120 CPU seconds and 135 elapsed seconds. Keep all
  original reference files unchanged.

## Additional central-band check

After observing two clear transverse segments away from the center,
check the complete central 3 Å strip used in the [opening bands](../../devtools/benchlab/opening_bands.py).
Clip every independent hull triangle to the closed interval
`|z| ≤ 0.15 nm`. Use the smallest probe (0.4 Å) and at most eight
levels of triangle subdivision. Require each leaf's three vertices
to be covered by a single expanded atom, including exact contact.
Uncovered samples or an insufficient budget do not prove a barrier.
The width is an exploratory choice. Do not optimize it on this case.

## What the reader measures

Call [`topo.get_boundary_passage(side_a, side_b)`](../../docs/content/user/reading_topography.md#can-the-probe-cross-the-tube-without-going-outside)
on a captured `shared_faces` result. Each group of source atom indices
selects every free hull patch whose triangle has all three vertices in
the group. With `by='patch'` supply free hull patch IDs from this result.
Selections may share atoms. They must have disjoint patch sets. Neither
mode can divide a patch. Preserve the selections with the mesh, query,
frame and probe radius.

The [implementation](../../topomt/dfnd/boundary_passage.py) shares
the finite-owner intersection with the original study. The public
query checks the atom map against the captured external links, groups
crossings and seams by owner and verifies connectivity within each
touched component. It uses the existing opening and parent readers.
The two side tables retain the patch, opening and component IDs.
`component_ids` is their intersection by owner. `components` describes
the union of owners, including parents hidden by the size filter.
See the [field definitions](../../docs/content/dfnd/classification.md#passage-and-confinement).
The query neither routes through the exterior nor builds a new mesh.

## Results

* [Thin tube](../../docs/content/benchlab/synthetic/thin_tube_r35/index.md#where-can-the-probe-leave-sideways).
  The first three probes reach both ends. At 0.4 Å three extra patches
  belong to **two** additional openings. Exact segments to the stored
  points at z ≈ −6.38421 and +3.20741 Å are clear. Both original radial
  tests at z = 0 fail. At 1.7 Å both endpoint selections are empty and
  the [fixed midpoint](probe_access_profile.md) remains enclosed.
* The separate [cover test](../../tests/test_public_boundary_passage.py)
  checks all four model digests against the frozen hull after changing
  only the probe. The smallest expanded balls cover the 24 clipped
  facets through 48 triangles and 297 leaves at maximum depth five.
  The two rings are on opposite sides of this strip, so every crossing
  passes through it. Larger probes preserve the cover by inclusion.
  This proves no escape to the hull while staying within the strip.
  It gives no maximum width and does not preclude escape elsewhere.
* [Cubic lattice](../../docs/content/benchlab/synthetic/simple_cubic_lattice/index.md).
  All three axis pairs agree with the analytic line and partition
  controls. At 0.625 Å one opening spans both sides. At 1.250 and
  1.875 Å there are four per chosen face plus sixteen others. Both
  larger cuts have empty sides, first with eight enclosed components
  and finally without a free center.
* [Separated gates](../../docs/content/benchlab/synthetic/separated_gates/index.md).
  The two end groups share a component at 1 Å and separate at 1.4 Å.
  At the latter radius triangles (0,2,4) and (1,2,4) have two common
  owners. The two patches of the first triangle are themselves
  disconnected. No catalogue or default query changes follow.

## Verification and next decision

On Ixtlilton with Python 3.14, time one warm-up and five repeated
queries on each already constructed Python tube graph. Median read
times in increasing radius order were 3.268, 3.716, 2.654 and 2.651 ms.
These are local observations. The independent cover and segment checks
run in the tests alone. The serial groups below passed 44, 31 and 54
tests respectively with both strict backends available.

```bash
python -m pytest --noconftest --receptor=llm tests/test_public_boundary_passage.py tests/test_boundary_passage.py
python -m pytest --noconftest --receptor=llm tests/test_reading_topography.py tests/test_feature_face_contacts.py tests/test_feature_depth_profile.py
python -m pytest --noconftest --receptor=llm tests/test_comparative_findings.py tests/test_reporting_protocol.py tests/test_public_projection_audit.py tests/test_dfnd_documentation.py tests/test_center_volume_balance.py tests/test_probe_access_profile.py
```

Ruff, the two targeted mypy checks, report and comparative registers
and serial Sphinx HTML with warnings as errors passed. Pytest executed
the guide example. Sphinx used temporary links to local extensions and
kept notebook execution off. Full-suite, installed-package, platform
matrix and remote CI checks remain for the regular validation checkpoint.

Keep [step 3](wet_feature_delivery.md#3-distinguish-opening-passage-and-confinement)
open. A common owner proves existence but does not identify the
routes or their indispensable portions. Next follow the fixed entry
and exit in the [four-lane experiment](../../docs/content/benchlab/synthetic/simple_cubic_lattice/lanes_protocol.md).
Compare the 16 closure patterns to the unmodified parent. Keep the
joint cut distinct from any one bypassable lane.
