---
summary: Bound disjoint probe-center volumes and propagate their uncertainty to chamber weights and entropic free-energy differences.
issue: https://git.uibcdf.org/MolI/topomt/issues/182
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

# Qualify configurational weights for strict probe regions and chambers

## What

For a neutral hard probe uniformly sampled in a specified finite support,
estimate equilibrium weights from the volume accessible to its center. A
chamber may contain several local regions and a tetrahedron may contain parts
of different chambers.

## How

Measure disjoint volumes, check their sum against an independent component or
whole-domain enclosure, then propagate interval endpoints through the ratios
and logarithms. Record the model, units, temperature convention and finite
support.
[Development plan](../DFND/probe_thermodynamics_and_kinetics.md#thermodynamics-of-nodes-and-chambers)

## Why

The verified shell volumes at 1.4 and 3.0 Å give a ratio of about 0.08194866.
At 3.0 Å the component has positive volume and zero probability of entry from
the ocean.
[Sealed shell volume certificate](../evidence/reference_validator_edge_volume_v1/original_retry/shell_with_opening/profile_1/verification.json)

## What was refuted

The shell distinguishes a zero entrance probability from zero configurational
weight. A whole-component bound alone leaves the weights of its local regions
undetermined.

## Scope and exclusions

This study covers the positional entropy of the ideal hard probe. The
source-dependent occupation of an excursion has its own experiment.

## Acceptance criteria

- Reproduce the shell ratio within the validator intervals and the
  corresponding configurational free-energy difference in units of kBT.
- Qualify the individual volumes on a split-carrier control and conserve
  chamber weight under subdivision. Distinguish proved zero, positive and
  unresolved volume in every reported ratio.
- Check the loss of habitable volume over a radius interval against the
  integral of the exposed expanded-sphere areas. Recover equal contributions
  on the ideal tetrahedron, unequal contributions on its authored variant
  and exposed areas on a partially buried control. Retain source atoms
  and incident regions for regional chemistry. [Wall-area study](../DFND/probe_thermodynamics_and_kinetics.md#wall-area-from-the-change-in-habitable-volume)
