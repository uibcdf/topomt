---
summary: Admit the frozen Pocketeer control as the first saved TopoMT input for BindingMT.
issue: uibcdf/topomt#199
status: resolved
opened: 2026-11-23
closed: 2026-11-24
severity: low
verification: reproduced
area: [third-party]
guard: tests/test_saved_provider_workflows.py::test_saved_pocketeer_fixed_member_receiving
normative:
blocked_by: []
supersedes: []
---

# Saved Pocketeer receiving for BindingMT

## What

TopoMT supplies the exact saved input and approves the first fixed-member
application requested in [Forgejo #73](https://git.uibcdf.org/MolI/topomt/issues/73).
The report dates refer to the Forgejo continuation of historical TopoMT #199.

## How

### Exact input and public reader

**Supplied.** Use the [committed Pocketeer archive](../pocketeer/evidence/pocketeer_saved_output_public_receptor_20261106.zip).
Extract both named members and call `topomt.load_provider_output(bundle_path,
molecular_system=source_path)`. The reader verifies the original bundle and
matches the supplied full source to the saved input context. To resave the
original evidence, use `output.save(path)`.

| File | Bytes | SHA-256 |
| --- | ---: | --- |
| `pocketeer_saved_output_public_receptor_20261106.zip` | 182226 | `a795eb8778f861ddff39e1cfc86284b87c6c819b1b53b788ffb33865a413f1cb` |
| `structural-control/source.h5msm` | 365600 | `6312e2b0b3c25f08df22302f380c4cd52dfdf98a8becb3d2796515b91e2d0ca8` |
| `structural-control/original.zip` | 41202 | `3b926b3f780ced981b1e5b17d060aa65b9b292b2ac9063837dbc9092123df042` |

The acquisition is Pocketeer `library` run
`22ee8bc47f7e6a64a6193955dd92c93b981fe3aecc34714a9d4f8cc589d24e82`.
Keep the recorded `distribution_version` (`0.4.0`) and separate provider
`version` (`0.3.0`). The full source has 745 atoms and two frames. The saved
run used zero-based source frame 1 and reference chemical state 0. The original
reverse-ordered request and ordered submitted map each cover 744 source atoms
(source atom 248 was omitted), with 638 entries on the filtered detector axis.

### Original-source correspondence

**Supplied** for the two atom-based views of `pocketeer:0`.

| View | Meaning and original-source correspondence |
| --- | --- |
| `member_atoms` | 84 positions in the order of `record.atom_indices`, with `record.atom_role == 'pocket_residue_atoms'`. These are exported pocket-residue members obtained by mapping the saved membership mask through the submitted source map. |
| `lining_atoms` | 32 positions in the order of the sorted unique union of `record.fields['alpha_sphere_defining_atom_indices']`. The per-sphere sets of four defining atoms are mapped from the filtered detector axis through the submitted axis to the original source. |
| `alpha_spheres` | 44 original sphere centers and radii. Assigning a source atom to a center is **unsupported**. The defining-atom correspondences are retained separately. |

Keep each named view and the original `volume` and `score` definitions.
The pocket ID and role are scoped to the saved run.

### First fixed-member enclosure

**Supplied.** BindingMT may derive an enclosure of the positions of exactly
the 84 `pocket_residue_atoms` of `pocketeer:0` on original source frame 1,
under saved reference state 0. Require successful recovery against the full
source and preserve its atom axis and coordinate frame. If the consumer uses
local indices or a local frame number, retain the explicit correspondence.
Declare the enclosure construction, coordinate units, axes and padding,
including zero padding when applicable, and verify containment of the
selected positions. Use BindingMT's `placed_geometry` assurance scope for
this application.

### Historical attribution

**Supplied.** Preserve `output.attribution is None` as explicit absence of
saved attribution. Public resave and recovery retain that state and the
original run. The frozen control is admissible with this absence. Positive
bibliography round-trip coverage requires an independently attributed case.

## Why

This gives BindingMT a reproducible input for its first adapter and a precise
geometric contract for the first application. The separate correspondence
for lining atoms lets a consumer display or inspect that geometry without
changing the input membership of the enclosure.

## What was refuted

The 32 lining positions cannot substitute for the 84 residue-member positions.
Moving source atom 45, which was submitted to the detector and is outside the
84-member set, causes the public reader to refuse the source. A match limited
to the exported members is therefore insufficient for recovering this run.

## Scope and exclusions

The enclosure covers atom positions. Claims about atomic radii, lining or
alpha-sphere support, a physical pocket boundary, probe-accessible volume
and binding applicability fall outside this admission. Other frames, changed
state or source, and reimaged coordinates require a separate application
assessment. BindingMT owns its adapter and enclosure verification. This
handoff covers saved recovery in the development composition.

## Acceptance criteria

The guard recovers the exact frozen input, checks both source correspondences
and the original sphere values, verifies public resave/recovery with absent
attribution, and refuses the changed source. It runs with both nm/ps and pm/fs
in `MolI_dev@3.14` against TopoMT reader source `f1caa85` and MolSysMT
`be9aadc06`. Engine imports, subprocesses and network access during recovery
are forbidden by the test. All 16 saved-workflow and reporting-protocol
checks passed. The installed-package and release matrices retain their own
qualification requirements.
