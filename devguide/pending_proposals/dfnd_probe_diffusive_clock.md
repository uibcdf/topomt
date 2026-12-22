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

## Paired tube experiment, 22 December 2026

The [frozen protocol](../evidence/dfnd_tube_clock_v1/protocol.md) holds
diffusivity, five axial preparations and scoring thresholds fixed. The
fully confined square-window passage is the primary tube. The
two-chamber tube at 2.03125 Å is the held-out case. The independent
Cartesian diffusion reference uses all-atom point and segment checks,
reflecting steric boundaries and both absorbing end planes. The
[symmetry refinement](../evidence/dfnd_tube_clock_v1/symmetry_refinement.md)
preserves the same equations and physical preparations in a smaller
lattice.

Both references meet the prescribed successive-grid criterion. The
maximum relative change in mean exit time was 2.61% in the straight
tube and 0.89% in the held-out tube. The final levels had 167,328
transient sites representing 606,267 sites at 1/512 nm for the straight
tube and 375,491 sites at 1/256 nm for the held-out tube. These
checks measure grid sensitivity under the chosen reflecting-boundary
discretization.

| Strict DFN clock | Worst mean-time error, straight | Worst mean-time error, held out | Worst exit-probability error, both tubes |
| --- | ---: | ---: | ---: |
| One state per region | 67.62% | 696.44% | 2.46 percentage points |
| Entry-face states | 67.27% | 686.28% | 2.46 percentage points |

On the original held-out mesh, the two symmetric near-mouth preparations
take 0.315 ns in the reference. The entry-face model gives 0.697 and
2.475 ns. Adding the [verified buried atoms](../../docs/content/benchlab/synthetic/two_chamber_tube/core_fields_protocol.md)
preserves the same free set and integrated volume. The entrance-resolved
prediction becomes 0.604 ns at both starts. This corrects the mesh
asymmetry on those preparations and leaves a 91.89% worst temporal error
on that mesh. Population conservation and exit-probability agreement
therefore support different conclusions from the time comparison.

The [BenchLab report and receipt](../../docs/content/benchlab/synthetic/square_window_passage/diffusive_clock.md)
provide all starts, conditional times, residual estimates and
reproduction commands. The receipt records source and input identities
and has SHA-256
`918e501c1b6cacedfc870487bd9db136132e17c4035e4f9a505afb20122faffe`.
The refined straight reference ran in 16.24 s at 298,384 KiB peak RSS.
The held-out reference ran in 21.77 s at 384,684 KiB peak RSS. Both
used one pinned CPU and one numerical thread in `MolI_dev@3.14`.

The focused test selection passed 26 tests in 16.07 s. Ruff, mypy and
both offline indexes passed. The strict Sphinx build of `0b820218`
verified 556 pages and 247,118 local links with notebook execution
disabled. The generated BenchLab download matched the frozen receipt.

The two candidate clocks fail the temporal acceptance criterion.
The following comparison replaces the exponential time of a region
with its local first-departure law on a finite band.

## First departure from a finite entry band, 22 December 2026

The [registered protocol](../evidence/dfnd_tube_clock_v1/entry_band_protocol.md)
uses the same free-center reference and prepares the probe on a
section inside a finite band. Departure ends at either adjacent
landmark. To distinguish incoming sides we propagate an upstream
preparation and condition its landing flux on reaching the target
before the opposite plane. For each finite band the results retain
the first two exit-conditioned moments. At the central band they
also retain the joint transforms at two prescribed Laplace parameters.
All seven original straight-tube landmarks and the central throat
landmark in the two-chamber case have recorded native axial patch IDs.

The [BenchLab comparison](../../docs/content/benchlab/synthetic/square_window_passage/diffusive_clock.md#what-changes-when-the-clock-measures-first-departure-from-a-band)
composes the local laws with the same five initial preparations.
In the two-chamber tube at 1/256 nm the worst mean-time errors for
uniform restart were 0.359% and 0.910% for the two widths. Retaining
arrival side gives 0.271% and 0.468%. The straight-tube check at
1/512 nm keeps both models below 0.18%. Exit-probability errors across
the four cases are at most 0.042 percentage points. The local time
comparison across successive grids is less stable than the aggregate
exit times. The maximum local variation at the finest comparison is
3.67% in the straight tube and 4.99% in the two-chamber tube.

This qualifies the axial reduction against the whole Cartesian
diffusion model on the declared tubes. Both use the same underlying
spatial diffusion generator. To qualify the physical clock on the
strict DFN, construct local transport laws for actual wet pieces
and their entrances, then check them on an independent held-out
geometry and its buried-site retessellation. The previous region
and entry-face clocks retain their recorded time discrepancies.

The [frozen results](../../docs/content/benchlab/synthetic/square_window_passage/finite_entry_bands_v1.json.gz)
have SHA-256
`cf0f26380aae47936ae794d003ef728220b161e90f9728adaafaed3fa5530cb7`.
The straight refinement at 1/512 nm took 57.33 s at 681,596 KiB
peak RSS. The two-chamber run at 1/128 and 1/256 nm took 124.24 s
at 752,328 KiB peak RSS. Each ran in `MolI_dev@3.14` on one pinned
CPU with one numerical thread.

The 24 focused tests passed in 18.09 s, including the analytic
finite-band reduction, the frozen receipt checks, the earlier tube
transport and volume checks, and the reporting protocol.
The strict Sphinx build of `42ffe150` produced 556 pages and the
local link check passed for 247,121 links. The generated download
matched the frozen receipt. Notebook execution was disabled.
