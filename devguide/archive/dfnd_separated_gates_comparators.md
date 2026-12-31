---
summary: Interpret two-gate synthetic outputs on independently located and certified spatial supports.
issue: https://git.uibcdf.org/MolI/topomt/issues/189
status: resolved
opened: 2026-12-06
closed: 2026-12-31
severity: medium
verification: measured
area: [dfnd, benchlab]
guard: devtools/tests/test_matched_passage_evidence.py::test_two_gate_reports_and_checked_crossing_have_different_scopes
normative:
blocked_by: []
supersedes: []
---

# What did each method detect at the two gates?

## What

The six-carbon [separated-gates case](../../docs/content/benchlab/synthetic/separated_gates/index.md)
has two locally permeable gates. At 1.0 Å a detour connects them in the finite
hull. At 1.4 Å a complete covered section separates them. The strict DFND
query recovers this change. The original OpenCASTp and AlphaSpace2 runs
report lateral pockets. Test which observations actually answer the same
question and what each reveals about the case.

## How

1. Freeze the input, 1.70 Å carbon radii, strict clearance, both probe radii,
   endpoints and exterior rule from the system notebook. Identify the two
   sides and gate patches in the same coordinates for every reader.
2. Use the [original receipts](../../docs/content/benchlab/synthetic/separated_gates/artifacts/separated_gates_v1/original_runs.json)
   together with the original comparison notebook. Keep the historical
   local-capacity result and the strict shared-face result identifiable.
   Record each provider's version, returned object, effective atom radii,
   seed, probe parameters and applicable domain. Show a fixed-parameter
   output once and mark which comparisons it can support.
3. Map at least the original OpenCASTp and AlphaSpace2 pockets onto the
   two sides. For any claimed route, verify its endpoints, collision-free
   continuous clearance and containment in the required domain. Cite the
   independent certificate for a lost route. A program that does not return
   a route can still supply a useful pocket location.

## Why

The same picture can show two pockets and two locally open faces while leaving
the passage question unanswered. A reader should be able to point to the
geometric evidence behind each conclusion.

## What was refuted

Locally open faces alone are insufficient evidence of through-passage in this
case. At 1.0 Å the colliding straight segment also fails to rule out a detour.
Neither observation diagnoses a defect in an external method.

## Scope and exclusions

One existing case and its two probes suffice. Use the existing applicability
studies for [CAVER](https://git.uibcdf.org/MolI/topomt/issues/111) and
[MOLE](https://git.uibcdf.org/MolI/topomt/issues/112) when relevant. The
[paired lattice study](../pending_proposals/dfnd_channel_wall_evidence.md) owns the separate
decision about the public name of a passage.

## Acceptance criteria

Publish a two-radius table and an annotated section or equivalent coordinate
record tying each entry to both gates. For each comparable observation give
agreement, an evidenced disagreement or the unresolved reason. Mark an
unreported quantity and an ineligible input separately. Include one observation
or methodological lesson contributed by another tool. Preserve a reproducer
and discuss any apparent strict-DFND discrepancy before changing the engine.

## 31 December 2026 replay

The [matched two-radius comparison](../../docs/content/benchlab/synthetic/separated_gates/index.md#where-do-the-original-detectors-find-pockets)
links the original detector reports to the two DFND carrier witnesses.
It records the independently checked continuous detour at 1.0 Å and
the complete hull separation at 1.4 Å. The AlphaSpace2 reporting filter
and the applicability of each comparison are recorded with the original
settings.

## Resolution on 31 December 2026

The [offline check](../../devtools/tests/test_matched_passage_evidence.py)
reproduces the entire matched receipt from the original detector outputs,
the two independent references and a fresh strict query. It preserves both
OpenCASTp definitions at both probes and the fixed AlphaSpace2 supports.
The observed reporting filter changes which results the user sees.
Passage and local pocket detection remain separate observables. This
comparison establishes no general limitation or ranking of the providers.
