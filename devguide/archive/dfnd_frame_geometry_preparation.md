---
summary: Reduce frame geometry setup cost while preserving owner-specific face diagnostics.
issue: https://git.uibcdf.org/MolI/topomt/issues/163
status: resolved
opened: 2026-12-03
closed: 2026-12-03
severity: medium
verification: measured
area: [dfnd, performance]
guard: tests/test_dfnd_frame_preparation.py::test_shared_planes_keep_separate_apex_flags_in_mesh_order
normative:
blocked_by: []
supersedes: []
---

# Preparing the geometry of a DFND frame

## Starting point and acceptance criteria

One instrumented native 2LYZ query spent 4.99 of 16.02 s receiving the
protein and preparing its substrate. Geometry initialization occupied 4.03 s
within that interval. Checking the opposite vertex against the face plane
occupied 1.57 s. Gate, residence and solvent-estimate batches accounted for
another 0.22, 0.72 and 0.58 s respectively. Separately, constructing the
exact atomic supports in the strict query took 7.11 s. A second, smaller
structure and both sets of nested timings are in the [worker study](dfnd_shared_supports_workers.md)
and its [receipt](../DFND/corrections/shared_support_workers_2026_12_03.json).

Start with the existing scalar `_gate_intrusion_suspect` and inspect the
immutable geometry produced before the strict query. Test whether the two
owners of a face can reuse its plane calculation. Their respective opposite
atoms, radii and diagnostic flags can differ. Compare bounded vectorized
batches and shared plane storage, measuring the complete public query. Include
degenerate faces and distances near the numerical decision boundary.

Acceptance requires agreement of both owner flags and all recoverable
probe-independent measurements, the default local-capacity result and the
strict wet and dry graphs. Reuse the frozen tube profiles and both protein
frames. Record fresh and repeated query latency and peak memory. A measured
decision to keep the existing implementation also closes the experiment.

## Result on December 3

Each group of up to 4,096 unique triangular faces now supplies the origin and
normal for all its incidences. The oriented Delaunay simplex gives the
opposite atom for each original mesh slot. Its coordinates and radius
determine that slot's diagnostic. Neighbours can receive opposite answers
on one shared face. A degenerate face retains the previous conservative
flag on every side. The diagnostic is prepared before a probe is selected.
The strict query computes physically connected face patches separately.
[Implementation](../../topomt/dfnd/core/clearance.py) ·
[Regression tests](../../tests/test_dfnd_frame_preparation.py)

The inclusive cutoff is sensitive to binary64 rounding. On 108 deliberately
near-tangent comparisons, changing the scalar norm and dot product to batched
reductions changed 14 decisions. Sorting the triangle's vertices before the
original scalar operations changed 26. Keeping the original vertex order
and three-component reductions matched all 108. The tests also cover a
collapsed face and normal magnitudes immediately below, at and above the
degeneracy cutoff. These counts describe constructed stress cases.

### Cost of preparing the owner flags

Each entry is the median of three calls in seconds with one CPU. The second
implementation batches incidences while constructing both copies of an
interior plane. The last two share those planes. Temporary space was
measured in a separate call. On lysozyme the one-batch version allocated
5.27 MiB at peak, and the 4,096-face version allocated 2.37 MiB. The scalar
loop used 0.03 MiB of traced temporary storage. These numbers measure the
diagnostic and exclude the rest of the frame.

| Input | Unique faces / incidences | Scalar | Batched incidences | All unique planes at once | Up to 4,096 faces |
| --- | ---: | ---: | ---: | ---: | ---: |
| Narrow tube, 1.4 Å | 913 / 1,780 | 0.1096 | 0.0088 | 0.0065 | 0.0057 |
| Wide tube, 1.4 Å | 737 / 1,388 | 0.0823 | 0.0073 | 0.0046 | 0.0047 |
| Crambin, 1CRN | 3,998 / 7,928 | 0.4849 | 0.0379 | 0.0239 | 0.0240 |
| Lysozyme, 2LYZ | 12,989 / 25,864 | 1.5061 | 0.1286 | 0.0841 | 0.0808 |

### Cost from protein PDB to public Topography

Each pair gives before → after median seconds, holding the clipping backend
fixed and using one core. Local Python has two first and two repeated calls
per revision and protein. Strict native has three of each. Each repeated call
rebuilds the same molecular frame. The pure Python strict route was also
checked once per revision. Its first calls took 10.62 → 9.75 s for crambin
and 37.20 → 35.87 s for lysozyme.

| Protein | Local Python, first | Local Python, repeated | Strict native, first | Strict native, repeated |
| --- | ---: | ---: | ---: | ---: |
| 1CRN | 2.82 → 2.30 | 2.46 → 1.65 | 5.11 → 4.76 | 4.34 → 3.91 |
| 2LYZ | 7.85 → 5.80 | 6.78 → 4.98 | 15.83 → 14.24 | 15.09 → 13.69 |

The highest process RSS among those lysozyme runs was 683 → 680 MiB for
local Python and 646 → 639 MiB for the strict native route. Full query
timings exclude the subsequent hash checks. The [measurement record](../DFND/corrections/frame_preparation_2026_12_03.json)
retains every protein repetition and its RSS, the four diagnostic variants,
the near-tangency example and nested phase timings. The [exact intersection
study](dfnd_spatial_cut_intersections.md) isolates the subsequent Rust change.

### What the comparisons cover

The two tubes at three radii each and the two protein frames supplied eight
profiles. All three supported query combinations matched their previous
complete raw results and public feature fields, identities, units and parent
links. The checks also fingerprint the frame arrays, every owner flag, the
residence kinds, the gate mapping and the dry records. On lysozyme, 14,562
owner flags are set out of 25,864. On crambin, 4,744 are set out of 7,928.
Agreement on these frames checks a change of implementation. The split-gate
and twin-pore synthetic systems provide independent physical references.

### Replay

The [driver](../../devtools/benchlab/frame_preparation.py) accepts all eight
case names in the measurement record. The first command uses the ordinary
local query. The second exercises the optional local intrusion policy.
The last uses one worker in the [development Rust extension](../DFND/corrections/validation.md#measured-rust-clipping-pilot).
Omit the library argument to check strict Python.

```bash
python -m devtools.benchlab.frame_preparation 2lyz --policy local_capacity --repeats 2 --check
python -m devtools.benchlab.frame_preparation narrow_1_4 --policy local_capacity --intrusion-policy block_suspect --check
python -m devtools.benchlab.frame_preparation 1crn --rust-library "$dfn_clip" --repeats 2 --check
```
