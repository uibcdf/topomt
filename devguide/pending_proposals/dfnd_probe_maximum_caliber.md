---
summary: Validate a maximum-caliber path reweighting and determine what independent observations can constrain.
issue: https://git.uibcdf.org/MolI/topomt/issues/186
status: open
opened: 2026-12-06
closed:
severity: medium
verification: inspected
area: [dfnd, benchlab, validation]
guard:
normative:
blocked_by: []
supersedes: []
---

# Test maximum-caliber inference against independent path observations

## What

For a fixed reference walk, initial distribution and stopping rule, evaluate
what measured path observables identify through minimum-relative-entropy
reweighting.

## How

Start with the two-exit analytic solution. Before fitting, record the prior,
support, independent observation with uncertainty and a separate prediction
target. Declare which rates or time scales remain unidentifiable.
[Development plan](../DFND/probe_thermodynamics_and_kinetics.md#maximum-caliber-as-an-inference-experiment)

## Why

Constraining one exit fraction changes the relative mass of the two path
ensembles while preserving the prior's conditional duration distribution
within each ensemble.
[Two-mouth reference ensemble](../evidence/dfnd_absorbing_walk_v1/README.md)

## What was refuted

An exit fraction alone cannot determine a physical clock or a new conditional
transit-time distribution.

## Scope and exclusions

The analytic reweighting is ready for a synthetic test. An empirical fit needs
independently supplied observations. A physical time claim also requires a
separately qualified clock.

## Acceptance criteria

- Recover the two-exit analytic reweighting, normalization and unchanged
  conditional duration distributions. Handle incompatible constraints on
  events with zero prior support.
- For an empirical claim, record independent fit and hold-out observations,
  uncertainty and sensitivity to the prior. Until these exist, record only the
  analytic result.

The [public two-exit operation](dfn_component_analysis_api.md) receives a
completed sampled prior and imposed fractions. Tests check normalization,
per-class hop means, saved-record replay and a zero-support constraint.
The empirical fit and independent prediction remain open.
