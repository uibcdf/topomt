---
summary: Determine when a coarse-grained DFN can reproduce independently known diffusion times.
issue: https://git.uibcdf.org/MolI/topomt/issues/185
status: partial
opened: 2026-12-06
closed:
severity: medium
verification: measured
area: [dfnd, benchlab, validation]
guard: tests/test_diffusive_interval.py::test_reflection_and_held_out_absorption_converge_to_analytic_times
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

## Ideal interval pilot, 22 December 2026

Fix symmetric finite-volume conductances from the cell width,
cross-sectional area and prescribed diffusivity. The reflecting endpoint
carries no flux and an absorbing endpoint uses the half-cell distance.
The [protocol](../evidence/diffusive_interval_v1/protocol.md)
prescribes the reflecting–absorbing primary interval, a doubled
diffusivity and a longer held-out interval with two absorbing ends and a
different starting region. Hold the conductance rule fixed across all
profiles. The analytic reference independently solves the diffusion
equation for the mean exit time with the specified start.

| Profile | Analytic mean (ns) | 64-cell mean (ns) | Relative error |
| --- | ---: | ---: | ---: |
| Reflecting–absorbing, first quarter | 12.239583 | 12.240601 | 0.00831% |
| Double diffusivity, first quarter | 6.119792 | 6.120300 | 0.00831% |
| Two absorbing ends, last quarter | 2.929688 | 2.931976 | 0.07813% |

Each doubling of grid size reduces the error by a factor of four on these
profiles. The local departure control exposes a different observable.
At positions one eighth, one half and seven eighths across one cell, the
independent diffusion probabilities of leaving to the right are
0.125, 0.5 and 0.875. The memoryless cell assigns 0.5 from each start.
Its mean holding time is 0.012207 ns. A center-start diffusion trajectory
first leaves the cell in 0.003052 ns on average. The corresponding
coefficients of variation are 1 and 0.8165. Near either end the analytic
mean falls to 0.001335 ns and the coefficient of variation rises to 1.5430.
Agreement on aggregate first passage survives these local differences.

The [tested result](../evidence/diffusive_interval_v1/results.json)
and [guard](../../tests/test_diffusive_interval.py) qualify the interval
and its held-out control. To qualify a clock on a strict DFN, use a
geometric control with independently bounded wet-region volumes,
independent entrance-conditioned times and specified crossing
conductances. Compare the memoryless region model with subdivision
or entry-resolved states on that geometry.

```bash
python -m devtools.benchlab.diffusive_interval diffusive_interval.json
```
