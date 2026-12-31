# Receiving an ordinary T-Rux mesh in DFND

**20 December 2026 · [TopoMT #197](https://git.uibcdf.org/MolI/topomt/issues/197) · [T-Rux #1](https://git.uibcdf.org/MolI/trux/issues/1)**

## Working direction

T-Ruxy (formerly T-Rux) is intended to become TopoMT's triangulation engine. While it
is experimental, run it in opt-in trials. SciPy/Qhull remains the
production triangulator and the operational reference for DFND.
Use the independent physical BenchLab references to judge provider
disagreements, particularly when valid triangulations differ on tied
cells.

Use the paired runs to improve both libraries. Check the prepared
input identity, native provider, finite mesh, wet and dry graphs and
public features. Measure the time and memory through the first
usable graph and on reuse. Share compact reproductions and requests
in the [T-Ruxy tracker](https://git.uibcdf.org/MolI/truxy/issues), using
existing issues for the locator and final cospherical faces.
A decision to adopt T-Ruxy should use repeatable evidence of physical
agreement and a measured benefit for relevant TopoMT workflows.
Keep the SciPy/Qhull baseline available when evaluating that decision.

The [27 December performance audit](truxy_performance_audit_2026_12_27.md)
separates triangulation, clipping, public records and repeated reads.
It includes the receiving order for the isolated experiments and the
[exact power-center trial](https://git.uibcdf.org/MolI/truxy/issues/19).

The [30 December CPU readback](truxy_cpu_public_readback_2026_12_30.md)
records the current opt-in receiving scope and the distinction between
atom-supported correspondence and selectors in each saved Topography.

The [31 December owner search](truxy_owner_receiving_2026_12_31.md)
admits a separate optional clipping diagnostic with the SciPy mesh.

## Provider and scope

At the start of the review, `../trux` was clean at
`83ab2d24f6f2c5e3ba347b5b525761e442fe573f`. Its local `main` was 29
commits ahead of its local record of `origin/main`. The active
interpreter was Python 3.14.10 in `MolI_dev@3.14` on Ixtlilton.
`import trux as trx` failed with `ModuleNotFoundError` and pip did
not find an editable distribution. The loaded T-Rux provider and
native SHA-256 are therefore **unavailable on this run**.

The contract review reads the checkout. The timing references below
use installed SciPy 1.18.1 and the independently built TopoMT Rust
clipping companion. The checkout revision identifies the Python API
reviewed here. A later pilot must record the binary returned by
`trx.provider_info()` even if the editable points to the same source.
The OpenCASTp team confirmed the shared environment state. Its
weighted pilot used a wheel in private scratch. That experiment has
its own prepared input and binary evidence.

### Incident locator update

The [provider report for T-Rux #2](https://git.uibcdf.org/MolI/trux/issues/2#issuecomment-15968)
records an isolated build of the experimental
`mesh.locate_incident(queries)`. It returns offsets, incident cell
IDs, exact-zero masks in the original oriented slots and interior,
boundary or exterior status. Its results agreed with an exhaustive
rational oracle, including `separated_gates` under two symbolic
orders. The 217 reported tests ran against that provider build.
The published source revision and the shared editable are needed
for the TopoMT receiving pilot. Record `trx.provider_info()` again
when the editable is available. The receiving tests still need to
exercise the rational fallback for anchor positions that binary64
cannot represent exactly. SciPy/Qhull remains the DFND baseline.

### Final face labels update

The [provider report for T-Rux #3](https://git.uibcdf.org/MolI/trux/issues/3#issuecomment-15982)
records an opt-in `face_labels` output. `mesh.faces.labels` is a
byte per row of `faces.vertices`, with 0 for an intrinsic interior
face, 1 for a cospherical interior face and 2 for the hull. The
independent oracle verifies that construction-time ties and final
cospherical faces differ. In `separated_gates` two tie events
occurred under each symbolic order and the final mesh contained
zero cospherical interior faces.

The report also replays the receiving runner with tetrahedra and
neighbors from isolated T-Rux binary
`02c008f3a533f92a7ce7da21633b28b7aea1d70f9278de97802b12227cf4db36`.
It matches the SciPy normalized mesh and DFND component-support
digests on 3PTB, 5CNA and `separated_gates`, including the three
anchor passage outcomes of the last case. The tests of the face
labels cover the provider. TopoMT's receiver has yet to consume
those labels. Record the published source and repeat the selected
checks with the shared editable before moving the receiving pilot
forward. Use SciPy/Qhull for the production comparison baseline.

## What the receiver can consume

DFND needs an ordinary 3D triangulation of the prepared atomic
centers in nm. Pass one C-contiguous, aligned, native float64 array
and keep its contents stable during the call. Atomic radii and the
probe enter later steric calculations. TopoMT owns the molecular
selection, frame, radius model and local-to-source atom array.

| Current T-Rux output | TopoMT consumer and remaining work |
| --- | --- |
| Oriented `simplices`, zero-based input row indices | `DelaunayMesh` can receive them directly. Keep oriented rows for face slots and a sorted copy for local support keys, residence and edges. Check positive orientation on the original coordinates and the absence of duplicate or silently omitted sites. |
| `neighbors` and `neighbor_slots` | Consume both against the original oriented slots. For each interior link require the same face on both sides and reciprocal `(cell, slot)` identities. Hull entries are both −1. The current receiver searches each neighbor row using `np.where`. Gather the reciprocal slot directly after validation. |
| `faces.vertices` and `faces.ids` | The sorted triples and one-based IDs can replace the current deduplication and first-appearance ranking. Compute one gate per vertex triple and gather with `ids - 1`. Gate values, intrusion checks, wet subpatches and actual permeable links remain DFND computations. |
| `edges.vertices` and `edges.ids` | The columns are the six lexicographic pairs of the **sorted** tetrahedron. Reuse the pair lookup and ID incidence. Preserve the current edge ID lookup order within each snapshot. Strict wet edges and dry contacts have independent geometry. |
| Optional `boundary_faces` | Useful when only the hull is requested. With full topology the `neighbors == -1` mask and face table suffice for a conforming mesh. Keep exact hull and coverage checks in the pilot. |
| `locator` | Current interpolation returns four source indices and weights for the first accepting cell. Use it only as a candidate entry point for an incidence-complete locator. |

Mesh rows, local slots and one-based first-appearance IDs are
snapshot-local. Apply the same permutation to neighbor columns if
vertex slots change, and translate the reciprocal slot in the
destination row as well. Convert to source IDs only at the consumer
boundary. Store source supports and provider/policy provenance for
cross-mesh comparison and cache identity. Preserve integer widths
where possible and widen explicitly where a consumer requires it.
See [mesh intake](../../topomt/delaunay_mesh.py) and
[DFND records](../../topomt/dfnd/graph.py).

The present constructor eagerly derives alpha-sphere centers and
radii, volumes, edge extrema, condition numbers and neighbor maps.
It also computes residence, solvent samples, unique face gates and
intrusion flags before a strict query. In strict mode, DFND still
reconstructs exact carrier planes, free local pieces, matching planar
overlaps, connected openings and dry support. The topology tables
describe incidence in the atomic mesh and do not describe the
probe-accessible graph. See the
[strict assembler](../../topomt/dfnd/region_graph.py) and
[planar seam checks](../../topomt/dfnd/core/mesh_seams.py).

## Priority of specialist requests

1. **Complete closed-cell point location, highest new routine priority.**
   Keep [T-Rux #2](https://git.uibcdf.org/MolI/trux/issues/2).
   Return offsets per point, every incident full-dimensional cell
   ID, and a four-bit exact-zero mask per cell in oriented vertex
   order. Include an explicit boundary or outside status. An
   orient3d sign on the actual coordinates must establish zero.
   Float64 interpolation weights cannot establish that predicate.
   Reuse the initial locator and traverse reciprocal faces on exact
   zeros on a certified conforming mesh. Compare to exhaustive
   containment, including face, edge and vertex stars and one-ULP
   offsets. For unmatched coplanar seams or rational positions that
   cannot be represented by binary64, DFND needs the existing exact
   fallback or a conservative candidate set. See
   [the current scan](../../topomt/dfnd/_anchor.py).
2. **Exact final cospherical face labels.** Keep
   [T-Rux #3](https://git.uibcdf.org/MolI/trux/issues/3).
   This is a priority for qualifying symbolic subdivision and
   diagnosing mesh-dependent dry features. It is optional for a
   first ordinary, nondegenerate intake. For each reciprocal
   interior face, test the opposite vertex with the unperturbed
   in-sphere predicate and original coordinates. Return a mask
   aligned with `faces.vertices` and separate hull faces. Group
   incident tetrahedra into parent cells through marked faces only
   if a caller requests it. Insertion time tie events contain
   intermediate and repeated predicates. They cannot supply this
   final face label. A marked face leaves wet passage, dry contact
   and probe ownership decisions with TopoMT.
3. **Reduce receiver work before requesting more provider kernels.**
   Run a checked adapter using the existing topology profile and
   stop reconstructing the supplied face and edge tables. Profile
   eager residence and solvent calculations against the strict-only
   use case. Measure exact clipping and dry assembly separately before
   considering any new radius-dependent provider API. Preserve
   both clipping backends and all full-dimensional dry cells.

The strict T-Rux request can refuse exact power ties, duplicate
positions, unsupported input or capacity. Preserve the structured
error and source IDs. An explicit symbolic policy for ordinary sites
can resolve supported ties without perturbing the centers. Record the
key order, thread budget, tested events, actual provider and any
fallback. Distinct tetrahedralizations of the same tied region can
all be valid. Avoid invisible coordinate jitter. Qhull's return
value alone does not certify positive volume or equality of
triangulations. Provenance must distinguish the two historical
TetraRex replays from this checkout review.

## Three reproducible cases

The [runner](../../devtools/benchlab/trux_receiving.py) pins the PDB
bytes, prepares frame 0 with the standard non-hydrogen and van der
Waals policy and prints a digest of coordinates, radii and source IDs.
Use the same input buffers for both triangulators, one CPU, and Rust
clipping with one worker for the strict graph. Request the T-Rux
`topology` profile. In the first receiving experiment inject only
its oriented tetrahedra and neighbors. Validate the other tables
independently before trying a direct-table adapter. The runner does
not select a provider for production.

| Case | What to compare against SciPy/Qhull |
| --- | --- |
| **3PTB**, 1,701 sites and 11,089 tetrahedra | Ordinary molecular fixture. Match sorted tetrahedral supports, remapped adjacency and `boundary_faces` on the same nondegenerate mesh. At 1.4 Å match physical parents, opening incidence, local wet supports and the dry graph. Use witness checks if an exact degeneracy yields a valid alternative mesh. |
| **5CNA**, 7,830 sites and 51,985 tetrahedra | Larger fixed prepared frame including all selected non-hydrogen sites. Pin the shared [input identity](#local-replay) rather than using an arbitrary 5CNA file. Check the same geometry and incidence as for 3PTB. Record native capacity and memory independently of the graph budget. |
| **Separated gates**, six sites | Check the explicit strict tie outcome. An admissible symbolic mesh must cover the same hull and have valid reciprocal and dry support on that mesh. At 1.0, 1.4 and 1.6 Å respectively require passage, separation and separation for the two fixed centers. Recover one percolating volume, then two pockets. Distinguish changes of raw mesh support from physical differences. |

### Local replay

```bash
python -m devtools.benchlab.trux_receiving 3ptb --provider scipy
python -m devtools.benchlab.trux_receiving 5cna --provider scipy
python -m devtools.benchlab.trux_receiving separated_gates --provider scipy
```

The 5CNA file is the existing OpenCASTp shared copy at
`/fast_data_2/MolI/opencastp/local_data/face-id-confirmation-2026-10-21/baseline/inputs/5cna.pdb`.
Its SHA-256 is
`820828ca6222c861b3f1ac6db7ba4cace2cbcfba9bb9337784a59a68340939c5`.
Use `--pdb` to point at another copy of those exact bytes. This
selection includes more sites than the earlier 7,232-site provider
benchmark. Compare the emitted prepared-array digests before computing
a ratio.

With the requested editable installed, repeat with `--provider trux`.
For the tie study, record both the default strict run and a separate
`--tie-policy symbolic` run. Match canonical mesh digests where
applicable. A mismatched but certified symbolic mesh needs physical
witness, opening and dry-support checks before acceptance.

| SciPy baseline | Mesh | Receiver after mesh | Strict query at 1.4 Å | Public projection |
| --- | ---: | ---: | ---: | ---: |
| 3PTB | 0.030 s | 1.552 s | 7.581 s | 0.367 s |
| 5CNA | 0.169 s | 6.901 s | 44.671 s | 1.450 s |
| Separated gates | 0.00029 s | 0.065 s | 0.013 s | 0.00085 s |

These are single bounded local timings in separate processes. The
receiver includes the current derived mesh and probe-independent
substrate precalculations. The strict query includes local free
geometry and DFND assembly. In 5CNA the largest measured receiver
substage was residence, at 2.74 s. The strict query dominated both
molecular timings. Peak process RSS was 468852 KiB for 3PTB and
1172720 KiB for 5CNA. The
[raw timings and graph counts](../evidence/trux_receiving_scipy_2026_12_20.json)
give the original values. They make no provider-to-provider speed claim.

## December 2026 replay records

The [checked-table pilot](trux_receiving_tables_2026_12_20.md) preserves
the pre-integration comparison, frozen JSON and isolated reproduction
patch on TopoMT `54deba83`. The patch applies to that historical source.
The pause check verified patch applicability and equality of the archived
raw query fingerprints for all three cases.
For current work use the integrated opt-in receiver below.

The [operational opt-in receiver and archived 2PK4 comparison](trux_opt_in_2pk4_2026_12_21.md)
record the shared editable and compare preparation, strict clipping and
public registration through the production receiver under [TopoMT #198](https://git.uibcdf.org/MolI/topomt/issues/198).
The [isolated optimization replay](trux_clipper_optimizations_2026_12_22.md)
measures the exact range index, shared normalization and dry-face
selection independently through the complete query.
The [2PK4 and 5CNA replay with the current strict clipper](trux_current_clipper_replay_2026_12_22.md)
separates triangulation, table handling, local partitions, assembly and
public projection. Both providers reproduce the wet, dry and public
fingerprints on the pinned inputs.

At the 23 December pause, `trx.provider_info()` in `MolI_dev@3.14`
reported the same native SHA-256 as the current strict replay,
`ea659759ac95fde32b956ce48c384f601c42a87a848edbda86aaeca711cb5774`.
The adjacent checkout had local edits at
`5c0923603fb5a65ac52ec286c014c2513eebf5ec`. Treat the
loaded native artifact and the source checkout identity as separate
evidence when resuming [#198](https://git.uibcdf.org/MolI/topomt/issues/198).
