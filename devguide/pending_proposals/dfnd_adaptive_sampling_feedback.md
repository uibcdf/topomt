---
summary: Test whether a live DFND access measurement improves adaptive exploration at a fixed budget.
issue: https://git.uibcdf.org/MolI/topomt/issues/193
status: open
opened: 2026-12-06
closed:
severity: medium
verification: inspected
area: [dfnd, benchlab, topography]
guard:
normative:
blocked_by: []
supersedes: []
---

# Can live topography guide the next sampling decision?

## What

Use a DFND observation to decide which trajectory replicas to continue or
replicate. A candidate event is a rare combination in which one gate opens
while a distant gate closes. Test whether the decision improves exploration
at a stated cost and whether the resulting weighted population is accurate.

## How

1. Freeze two synthetic pockets, their anchor and gate definitions, atom
   mapping, probe and independently known joint-state probabilities. Use
   replay first to verify the event flag at each decision step, including a
   genuinely closed gate, an unresolved match and a deliberately late result.
2. Try one gradient-free scheme such as weighted ensemble with an unbiased
   propagation step between resampling decisions. Compare ordinary sampling,
   volume-based resampling and access-based resampling from the same initial
   distribution. Match the total propagation effort and also report results
   at matched wall time including DFND. Use independent repetitions.
   [Weighted ensemble methodology](https://pmc.ncbi.nlm.nih.gov/articles/PMC5896317/)
3. Record the frame, simulation time, physical replica and parent identifiers,
   weights before and after resampling, randomized decisions and seeds. At a
   decision boundary consume the matching result or use a declared fallback.
   A stale frame may carry a different gate state. Keep both offline replay
   and end-to-end costs, including waiting, skipped observations and queue drain.
   [Existing live/offline pilot](../archive/dfnd_periodic_sustained_lysozyme.md)
4. Report time or cost to first qualified event, weighted joint-state
   probability against its reference, and uncertainty across independent
   runs. A replicated history supplies no new independent first arrival.
   Keep trajectory genealogy when quantifying sampling uncertainty.

## Why

The observer pilots already return per-frame Topography during OpenMM
integration. A feedback study asks whether acting on an opening leads to
better sampling than measuring it afterwards. Pocket volume and shape have
already guided enhanced sampling. A similar-volume control tests the added
value of locating access through a particular gate.
[Pocket-shape enhanced sampling](https://pubmed.ncbi.nlm.nih.gov/30883122/)

## What was refuted

A correct online observation establishes the geometry of a captured frame.
It leaves the sampling law after feedback to be specified. Raw frequencies
after preferential resampling can over-represent the selected event. Likewise,
a change in a discrete opening count supplies no coordinate gradient for
biasing forces.

## Scope and exclusions

Begin with a blockwise decision on one controlled model. Biasing integrator
forces would require a suitable differentiable coordinate and independent
checks against the geometric event. Equilibrium probabilities in a biased
ensemble require the appropriate weights. Physical kinetics requires a
method-specific justification and treatment of time and trajectory histories.

## Acceptance criteria

Replay every decision and its source frame, verify conservation of total weight
at each resampling, and check the weighted estimate against the reference.
Compare event yield, uncertainty, decision latency and resource use at matched
cost, including unfavorable outcomes. Preserve the static synthetic work and
the [sequential-gates passage study](dfnd_time_ordered_gates.md) as separately
scheduled work.
