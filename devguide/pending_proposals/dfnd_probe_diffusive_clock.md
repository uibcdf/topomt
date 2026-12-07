---
summary: Determine when a coarse-grained DFN can reproduce independently known diffusion times.
issue: https://git.uibcdf.org/MolI/topomt/issues/185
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

# Calibrate a diffusive clock for the probe on synthetic controls

## What

Establish whether a continuous-time model on strict probe regions can predict
physical waiting, exit and transit times for a specified diffusivity, geometry
and boundary conditions.

## How

Use independently bounded local volumes and symmetric conductances with stated
units. Test spatial refinement, the starting distribution and the effect of
the entry face on holding times. Fix the clock on one control and reserve
another for prediction.
[Development plan](../DFND/probe_thermodynamics_and_kinetics.md#kinetics-from-a-node-to-a-basin)

## Why

Rescaling every conductance leaves equilibrium volumes and exit fractions
unchanged while rescaling all times. Agreement with the two-mouth step
experiment alone cannot determine a time scale.
[Analytic waiting and flight controls](../evidence/dfnd_absorbing_walk_v1/README.md#exit-from-a-node-exit-from-a-basin-and-flight-between-basins)

## What was refuted

Assigning one fixed time to each graph hop has no independent calibration in
the existing pinhole study.

## Scope and exclusions

This is a candidate diffusion model for a neutral hard probe. A time in
seconds can be reported only for a model and preparation validated against an
independent physical reference.

## Acceptance criteria

- Recover the analytic first-passage time on a reflecting/absorbing interval,
  its scaling with diffusivity and convergence with spatial refinement.
- Predict a held-out geometry or preparation with tolerances justified before
  fitting. Report uncertainty, deviations from memoryless holding and the time
  scales supported by the evidence.
