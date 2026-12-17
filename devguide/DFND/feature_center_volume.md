# Center volume on a registered wet feature

**Step 2b, first protocol · 16 December 2026 · [#37](https://git.uibcdf.org/MolI/topomt/issues/37),
[#38](https://git.uibcdf.org/MolI/topomt/issues/38) and
[#179](https://git.uibcdf.org/MolI/topomt/issues/179).** Start from
`71fd79c` and the [accepted contacts](strict_contact_contract.md).
Freeze the following checks before implementing the reader.

## Acceptance on the six-carbon gates

* Use the packaged `separated_gates.pdb`, SHA-256
  `643643ccbb4820cbc4e7f19e4b226bba1bad420ffeef06893d37188fd0fe8132`.
  Keep all atoms, frame zero, elemental van der Waals radii, 1.0 and
  1.4 Å, `shared_faces`, `positive_area`, no size filtering and one
  worker. Use the nm, ps, radian policy. Reconstruct the exact
  center-hull model from the molecular input and check it against
  both the received query and the [signed moments](local_moments.md).
  Those earlier calculations used face grouping. Match the physical
  model, carriers and regions before comparing the measures.
* Use the original [archive](../../docs/content/benchlab/synthetic/separated_gates/moments_separated_gates_v1.json.gz),
  SHA-256 `5138ec706aad3e4de61e40917dfb88eea1453e4100eb547ef2a15e6d0acd6397`.
  Require interval overlap per local region, per carrier, per parent
  and for the whole hull. Retain the earlier absolute interval width
  limit of 1e-12 nm³ on each reported volume, including outward conversion
  to binary64. Never accept a wide interval on the strength of overlap.
* The previous face reduction uses the same divergence identity as
  the proposed native integral. Its numbers alone cannot establish
  independent agreement. Retain the independent power-cell topology
  check and the separate direct box subdivision of the two physical
  halves. Require intersection with the latter at its own 0.01 nm³
  width limit. For a split carrier, replay the local box test on each
  half at depth 7. Check the signs of the witnesses against the signed
  first moments. Reject exchanged owners even when the volumes agree.
* At 1.0 Å expect one component and four local contributions. At 1.4 Å
  expect two components and six contributions across four tetrahedra.
  Both shared carriers must contribute exactly once to each pocket.
  Each region keeps its own strictly free witness on its original
  carrier. Test a stale witness, wrong feature, non-default units and
  missing optional recorder. Preserve the previous whole-carrier guard.
* Start with one CPU, one numerical thread, 4 GiB address space, 120 s
  CPU and 135 s wall per process. Measure query and optional reading
  separately. Stop for review on any discrepancy with the matched
  reference before changing detection or feature assignment.

## Reader contract

`topo.get_feature_center_volume(feature_id)` integrates the set of
strictly allowed center positions belonging to one registered parent
inside the atomic-center hull. Include enclosed parents. Keep local
region IDs, source atom indices, result, mesh, frame, probe and units.
Every volume carries bounds. Report insufficient precision separately
from unsupported input. A missing parent or invalid captured support
cannot yield a volume of zero. This evaluation creates no new feature.
The [next delivery](feature_centroid.md) adds an optional centroid and
checks its location. Subsequent measurements cover the [openings](feature_opening_areas.md),
[curved wall](feature_wall_areas.md) and [both volume balances](center_volume_balance.md).
The [body sweep](wet_feature_delivery.md#2c-measure-body-reach-on-demand) remains separate.

## Implementation and arithmetic

The [reader](../../topomt/dfnd/feature_volume.py) checks the captured
query and its region owners, then visits just the requested parent's
tetrahedra. It reconstructs the local power diagram using the strict
DFN model of all selected atoms. A site elsewhere can cut a tetrahedron.
Minimum power identifies the ball to exclude within each piece. The
[volume implementation](../../topomt/dfnd/core/region_volume.py) checks
that the sum of signed cell determinants equals the original carrier
determinant exactly. Lower-dimensional pieces contribute no volume.
Free witnesses recover the labels of all siblings together. Incident
passages must lie on the carrier boundary and resolve to the same label
as the region they serve.

For an owner center $c$, expanded radius $R$ and distance $r$ from $c$,
the field $(x-c)(1-R^3/r^3)_+/3$ has unit divergence in the free part
and zero normal flux on the ball. Restrict the flux to each planar
facet. The [planar Green reduction](reference_validator_edge_integration.md#radial-green-reduction-on-a-face)
gives a second field with zero flux on the circular cut. Integrate
directly on the oriented polygon edges. This route shares the flux
identity with the developer reference. It uses its own implementation
and does not call the verifier.

Take an edge $y+t e$ relative to $c$, outward normal $N$ and
$0\leq t\leq1$. Define

```text
a = e·e                  v = y·e + a t          q = v²
α = y·N                  β = y·(e × N)
H = α²/(N·N)             D = β²/(a N·N)          q0 = max(0, a(R²-H-D))
```

Zero $\alpha$ or $\beta$ gives zero flux. Otherwise the signed
factor is $\alpha\beta/(3N\cdot N)$ with magnitude $\sqrt{aHD}/3$.
Absorbing this magnitude into the two angle terms gives

```text
P(q) = [ sqrt(q H D / a)/2 - W atan(sqrt(q/(a D)))
         + R³ atan(sqrt(H q / (a D (H+D+q/a)))) ] / 3
W = sqrt(H) (3R²-H)/2  if H ≤ R²,  otherwise R³.
```

At each endpoint with $q>q_0$, add
$\sigma\,\mathrm{sign}(v\alpha\beta)[P(q)-P(q_0)]$ to the endpoint's
region, with $\sigma=-1$ at the start and $+1$ at the end. The radial
distance increases away from the line minimum on either side. Each
free part therefore reaches a free endpoint. If both ends lie on
one free branch, they share a label and the terms at the cut cancel.
At a tangent contact the two sides keep their own labels. No extra
connection is inferred from equality.

Geometry and cut decisions use rationals. Integer square roots bound
the radicals on a grid with 192 binary fractional places. Four
half-angle reductions bring each arctangent argument below 0.1.
Directed rounding bounds the alternating series and its first
omitted power bounds the remainder. Accumulate signed bounds before
converting each requested total to an outward pair of binary64
endpoints in nm³. A strict wet region has positive volume. A
nonpositive upper bound contradicts that support. A lower bound
that reaches zero or an interval wider than the budget yields
`unresolved` and no point estimate. Reporting units and model
uncertainty remain separate from this numerical budget.

## What passed on the fixed inputs

The [executable checks](../../tests/test_feature_center_volume.py)
apply the gates above to both Python and Rust graphs. The optional
integral itself runs in Python for both. In Å³, rounded for reading,

| Probe | Parent | Contributions | Total |
| --- | --- | --- | ---: |
| 1.0 Å | PRC-1 | 8.810851 + 12.748596 + 12.748596 + 8.810851 | 43.118894 |
| 1.4 Å | POC-1 | 3.100201 + 9.788277 + 3.100201 | 15.988678 |
| 1.4 Å | POC-2 | 3.100201 + 9.788277 + 3.100201 | 15.988678 |

The 1.4 Å parents together account for 31.977356 Å³. Their two
shared tetrahedra each contribute **two** distinct local volumes.
The earlier whole-carrier query still rejects this ambiguous scope.
The [user example](../../docs/content/user/reading_topography.md#how-much-space-belongs-to-each-pocket)
starts from the PDB and reads both parents.

Supplementary controls include a sealed tetrahedron, two throat
fixtures at three settings on each of two meshes, signed facet flux
at plane and edge tangencies, and a separate closed-form check.
For the latter, take the positive coordinate unit tetrahedron in nm.
Put expanded spheres with radii $1/8,1/16,1/8,3/32$ at the origin
and axis vertices and one of radius $1/8$ at $(1/4,1/4,1/4)$.
The probe radius is $1/32$. These spheres are disjoint and the last
one is internal. From $1/6$ subtract the complete inner ball and
four sectors of volume $\Omega_i R_i^3/3$. The solid angles are
$\pi/2$ at the origin and $2\arctan(3-2\sqrt2)$ at each other
vertex. This test requires the output interval to contain the
independent sector result. The tube checks exercise very small
positive support and mesh variation. They share the reference flux
identity. None of these checks establishes protein accuracy.

## Cost on the six-carbon input

Ixtlilton, Xeon E5-2630 v4, MolI_dev@3.14, Python 3.14.10,
NumPy 2.5.5 and SciPy 1.18.1. One pinned CPU, low priority and
one thread per library. Use the [molecular helper](../../tests/test_feature_face_contacts.py)
with the settings above. Time one query and four calls on its first
parent with `perf_counter` in the order shown, in one process.
No persistent cache of region volumes is used.

| Probe | Network | Query (ms) | First read (ms) | Median next three (ms) |
| --- | --- | ---: | ---: | ---: |
| 1.0 Å | Python | 561.53 | 69.38 | 61.38 |
| 1.0 Å | Rust | 92.48 | 61.31 | 61.61 |
| 1.4 Å | Python | 98.60 | 47.99 | 46.91 |
| 1.4 Å | Rust | 92.40 | 47.37 | 45.94 |

The process used 3.76 s wall and peaked at 285928 KiB including
imports and all four queries. Initialization and shared load affect
these observations. Use them to budget this fixture only. A caller
who reads both parents currently reconstructs the two shared carriers
twice. Consider reuse within a multi-parent request only after measuring
a larger case and accounting for retained memory.

## Reproduction and limits

On 17 December 2026 the four serial groups passed 53, 58, 17 and
18 tests from source with the locked offline Rust extension. Use
one CPU and the limits above. The last two groups protect structural
coverage and the evidence register. They do not extend the volume
checks to all 21 profiles.

```bash
python -m pytest --noconftest --receptor=llm tests/test_feature_center_volume.py tests/test_feature_face_contacts.py tests/test_dfnd_volume_precision_contract.py tests/test_regional_moments.py
python -m pytest --noconftest --receptor=llm tests/test_reading_topography.py tests/test_dfnd_documentation.py tests/test_feature_depth_profile.py tests/test_dfnd_shared_faces.py tests/test_channel_mouth_profile.py
python -m pytest --noconftest --receptor=llm tests/test_face_contact_panel.py
python -m pytest --noconftest --receptor=llm tests/test_comparative_findings.py tests/test_reporting_protocol.py tests/test_public_projection_audit.py
```

Ruff, the targeted mypy checks, both offline registers and the
single-worker Sphinx HTML build with warnings as errors passed.
The build used existing local documentation extensions and disabled
notebook execution. The reader test runs the Python examples directly.
Full-suite, installed artifact and platform checks remain at the
regular qualification checkpoint. Continue [step 2b](wet_feature_delivery.md#2b-measure-the-selected-support)
on the registered island and box controls.
