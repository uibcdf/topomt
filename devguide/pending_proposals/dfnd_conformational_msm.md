---
summary: Determine which associations between topographic features a conformational state model can recover.
issue: https://git.uibcdf.org/MolI/topomt/issues/192
status: partial
opened: 2026-12-06
closed:
severity: medium
verification: measured
area: [dfnd, benchlab, topography]
guard:
normative:
blocked_by: []
supersedes: []
---

# Topographic observations on a conformational Markov state model

## What

For two mapped sites, ask how much of their association follows from the
molecule switching conformation and how much persists among structures in the
same state. The states belong to the molecule. The separate [probe-walk model](../DFND/probe_thermodynamics_and_kinetics.md)
describes a probe moving in the free space of a given structure.

## How

- For structures without a time order, compare their topographies and report
  the distribution under the supplied sampling weights. Populations give a
  state-weighted average. To study evolution, obtain the transition matrix
  $T(\tau)$, its physical lag $\tau$, state assignments and supporting dynamics.
  Ordering state representatives by ID would invent a trajectory.
- For each state estimate the distributions of both observations on matched
  member frames. Retain their *joint* distribution, coverage and uncertain
  feature identities. A single representative may hide a gate switching
  within its state. At zero lag the total covariance includes both the
  covariance of the state means and the mean within-state covariance.
- For a stationary MSM with row-stochastic $T$, weights $\pi$ and centered
  state means $a_i,b_i$, the model predicts the lagged covariance of the
  **state means** as $\sum_{ij}\pi_i a_i [T(\tau)^k]_{ij} b_j$. Compare this
  projection with observed same-trajectory pairs at $k\tau$. Residual
  within-state motion or a poor state partition can change the observed
  covariance. Check lag sensitivity, sampling coverage and held-out transition
  predictions before interpreting physical times. Carry uncertainty in both
  feature assignments and transition estimates. [MSM validation](https://doi.org/10.1063/1.3565032)

## Why

Consider two equally populated conformations. In one, gate A is open and B
closed. In the other, B is open and A closed. Use indicators 1 and 0. Both
models below give a same-frame covariance of $-1/4$. The probabilities of
remaining in either state distinguish their behavior one lag later.

| Probability of remaining in each state | One-lag covariance | One-lag correlation |
| ---: | ---: | ---: |
| 0.90 | −0.20 | −0.80 |
| 0.60 | −0.05 | −0.20 |

The two rows use the same structures and state populations. Assigning both
gate configurations to a single state tests how much association a coarse
partition hides.

## Executed analytic controls (2026-12-07)

The [BenchLab calculation](../../devtools/benchlab/conformational_msm.py)
accepts the transition matrix, stationary populations, a physical model lag
and the paired gate observations for each populated state. It gives the
covariance from A now to B at the requested lag and separately retains the
same-frame covariance measured on the member pairs. Members have equal
weight within a state. The supplied populations weight the states. Missing
observations require an explicit coverage decision before this calculation.

The [regression](../../tests/test_benchlab_conformational_msm.py) recovers
both table rows at a prescribed 2 ps lag and their analytic values at zero
and two lags. Combining both configurations in a single state gives zero
projected covariance and undefined projected correlation, while the measured
same-frame covariance remains $-1/4$. An unequal-population control
checks that the between-state term ($+1/18$) and within-state term ($-1/6$)
can even give opposite signs for the projected and observed ($-1/9$)
same-frame covariances. A directed three-state control checks the order of
the two observations and invariance under a common permutation of state IDs.
A reversible three-state model gives $-1/16$ in either site order after two
lags, as required by detailed balance.

These prescribed probabilities and clocks test the calculation. The next
measurement needs two gates with independent geometric references at a fixed
probe, identified on matched frames as in [#154](https://git.uibcdf.org/MolI/topomt/issues/154).
Compare the projection with direct lagged pairs from held-out trajectories
and report coverage and uncertainty. Different probes on the same geometry
provide a radius series, with no conformational time variable.

## What was refuted

Populations and representative conformations alone cannot determine a
relaxation time. For a reversible equilibrium process and instantaneous
position-only observables, $C_{AB}(\tau)=C_{BA}(\tau)$. Even a resolved
lagged covariance then supplies no arrow of causation.
[Time-lagged covariance under reversibility](https://publications.imp.fu-berlin.de/1997/1/17_JCP_WuEtAl_KoopmanReweighting.pdf)

## Scope and exclusions

Consume a supplied conformational model. Fitting a new general MSM estimator
and inferring allostery from morphology are outside this study. Begin with the
analytic control and synthetic geometries. The [feature correspondence study](https://git.uibcdf.org/MolI/topomt/issues/154)
owns the molecular support for comparing two sites.

## Acceptance criteria

Recover both table rows at the declared lag, their invariance under state
relabeling, and the failure of state means to resolve the one-state control.
For held-out trajectories with adequate observations, put direct and projected
estimates side by side with uncertainty and effective coverage. If only
structures or weights are available, return the supported ensemble summary and
identify which temporal estimates remain undetermined.
