# Stage 6 closeout for static DFND geometry

The [public delivery stage](feature_and_motif_development_plan.md#6-review-and-deliver-each-result)
qualifies on the declared synthetic controls. The decision concerns the
geometry and the public reading of those controls. The [family
matrix](stage_6_family_coverage.md) gives the tested scopes and the open
transfer questions.

## Acceptance

| Check | Evidence |
| --- | --- |
| Independent geometry and source identity | The near elbow, reserved stepped outlet and local wall edit qualify nine supplied cuts against all-atom reference connectivity and independently integrated center volumes. The [study](../../docs/content/benchlab/synthetic/chamber_with_four_windows/nonaxial_admission.md) keeps the model, window coordinates, fixed probe of 0.9375 Å, certificates and bounds. |
| Public answer for ambiguous extents | The [chamber query](../../docs/content/user/reading_topography.md#how-much-of-a-chamber-is-shared-by-several-cuts) returns common, possible and disputed support across the admitted alternatives. It preserves the original physical opening IDs, arm assignment, rejected cuts and source, mesh, frame and probe identity. Python and Rust agree with the independent bounds for the nine cuts and all three envelopes. |
| Geometry and registry invariants | The [chamber guard](../../tests/test_feature_chamber_evaluation.py) checks wet and dry fingerprints, opening ownership, public records and a stale capture. The checked two-opening case returns a single extent. The four-opening cases return three. The three-mouth [junction guard](../../tests/test_feature_junction_evaluation.py) exercises the shared implementation. |
| Feature admission and relations | The [registered axial slice](registered_axial_chambers.md) can issue two distinct `Chamber` identities and two `part_of` relations when their support and shared throat qualify. Nonaxial alternatives are measurements on their parent Channel. Independent support and a qualified admission rule are needed for further registry entries. |
| Whole-feature interpretation | The [family review](stage_6_family_coverage.md) records void, single-opening depression, channel, percolating, mouth and several-motif controls. Use passage and confinement observations together where both apply. Keep the [current catalogue](feature_catalog.md) for whole-feature names and report the physical support of a local observation. |
| Negative result and cost | The [two-scale area test](../../docs/content/benchlab/synthetic/chamber_with_four_windows/nonaxial_admission.md#does-sustained-narrowing-choose-the-reference-window) chooses a cut 0.625 Å before the construction window in all three controls. Minimum area and earliest full-sleeve closure agree with the three reference windows here. The earlier competing-neck series found two matches in six. The area replay used one worker, 15.58 s and 164,800 KiB peak RSS. |

The chamber query is opt-in, with volume integration separate. On the local
wall edit, capture and registration took 0.45 s with Python and 0.33 s with
Rust. Evaluating the three alternatives took 0.54 s and 0.57 s without
volume integration, and 2.44 s and 2.69 s with it. These are single runs,
with one worker and 194,148 KiB peak RSS across the process.

## Review of query policies

Four packaged inputs were replayed at 1.4 Å with SciPy/Qhull, the Python
query and `min_size=0`. The [receipt](../evidence/stage_6_policy_review_v1.json)
contains the source hashes, mesh and result keys, and separate mesh,
detection and registration times. The run took 18.68 s at 342,988 KiB
peak RSS on one worker. A second run reproduced every recorded outcome
apart from timings.

| Case | Public parents and registered mouths with `local_capacity/face` | With `shared_faces/face` | Strict dry banks with `face` → `positive_area` |
| --- | --- | --- | ---: |
| Separated gates | 1 Percolating, 0 Mouths | 2 Pockets, 2 Mouths | 0 → 0 |
| Narrow tube | 1 Channel, 5 OpenConcavities, 1 Groove, 8 Mouths | 1 Channel, 2 Mouths | 1 → 1 |
| Surface groove | 1 Groove, 2 OpenConcavities, 3 Mouths | 1 Pocket, 1 Mouth | 9 → 1 |
| Displaced cube | 1 Groove, 3 OpenConcavities, 4 Mouths | 1 Pocket, 1 Mouth | 1 → 1 |

The strict wet graph, original openings, public family counts and dry cell
membership agreed under `face`, `positive_area`, `edge` and `vertex` in
all four cases. Query identity correctly changed with policy. The
separated-gates result follows its independently verified split. The
groove demonstrates the significance of positive-area contacts between
differently triangulated faces. The cube here uses 1.4 Å. The
[49-opening lattice profile](lattice_exposure.md) uses 0.4 Å.

Retain the DFND defaults (`local_capacity` and `face`) for compatibility.
Scripts requesting the geometric panel should pass
`connectivity_policy='shared_faces'` and `dry_adjacency='positive_area'`
explicitly. Changing the defaults would change feature counts, query keys
and the interpretation of saved workflows, and needs a separate adoption
decision. This command runs the [four-case replay](../../devtools/benchlab/stage_six_policy_review.py).

```bash
python -m devtools.benchlab.stage_six_policy_review policy-review.json
```

## Delivery verification

The focused suite on Python 3.14.10 passed 37 tests in 51.58 s with
227,776 KiB peak RSS in the process. It includes the independent receipt
checks, the executable public chamber example and local report-protocol
checks. Ruff, focused mypy and the offline indexes passed. The isolated
Rust clipping wheel has SHA-256
`695171362c8211982b004752fe25cf0ddd628cca6d01965bf66e07fc6075a14b`.

The wheel from `a4b8b4869eab8855cf9f8978e6b69343ef011460` passed 13
tests from a separate import directory in 30.27 s. The package files
for the public and native chamber routes match that source byte for byte.
The wheel has SHA-256
`bb20f298457f27bd6e0e92b3750d04e3f968a45bd123448d965a3795a5072a8f`.
Its local `.dirty` version suffix comes from the scratch build's generated
version file. This is targeted delivery evidence for Python 3.14.

The strict Sphinx build of the same public source verified 553 HTML pages
and 244,189 local links with notebook execution disabled. The build took
76.69 s, with 473,608 KiB peak RSS. The replay from that commit and the
generated download reproduce the frozen profile byte for byte.

## Remaining research

Broader admission of nonaxial chambers and internal windows retains the
held-out criteria in [#38](https://git.uibcdf.org/MolI/topomt/issues/38) and
[#179](https://git.uibcdf.org/MolI/topomt/issues/179). Route-scale enclosure
and dry-bank transfer retain their scope in
[#180](https://git.uibcdf.org/MolI/topomt/issues/180). General whole-feature
refinements need their own geometric and public interpretation tests.
The [fixed-DFN probe studies](probe_thermodynamics_and_kinetics.md) and
the [dynamic topology plan](dynamic_topology.md) have separate criteria.
