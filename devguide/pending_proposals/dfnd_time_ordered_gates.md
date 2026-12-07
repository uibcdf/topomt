---
summary: Qualify continuous probe passage through two gates whose order of opening changes the outcome.
issue: https://git.uibcdf.org/MolI/topomt/issues/187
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

# Time-ordered passage through a pair of gates

## What

Determine whether a probe starting on one side of a chamber can reach the
other side by a fixed deadline as its two gates open in sequence. This is the
first designed synthetic trajectory in the [implementation itinerary](../DFND/feature_and_motif_development_plan.md#implementation-handoff).

## How

Freeze two continuous schedules with the same gate openings in opposite
orders. Independently check a path and a safe waiting position in the forward
case and a complete barrier over the observation window in reverse. Specify
the between-frame motion and retain any interval left unresolved.
[Trajectory design and acceptance tests](../DFND/dynamic_topology.md#passage-through-two-gates-in-time-order)

## Why

An entry followed by an exit can allow passage even if the chamber never
has both gates open together. Reversing their order gives an independent
negative control with the same opening frequencies.

## What was refuted

Permuting the frames preserves the fraction of frames in which two positions
are connected. That statistic alone cannot recover the order of passage.

## Scope and exclusions

The deliverable is geometric reachability for a prescribed motion and
starting side in a finite hull. [Forgejo #154](https://git.uibcdf.org/MolI/topomt/issues/154)
tracks correspondence across structures. Diffusive transit times require
the [separate physical-clock study](dfnd_probe_diffusive_clock.md). The
molecular trajectory and the two synthetic schedules have distinct evidence
requirements.

## Acceptance criteria

- Freeze matched gate schedules and independently establish that all interior
  source-to-target routes must pass both gates. Keep exits to the ocean
  separate and retain the same initial condition and deadline.
- Recover forward passage with a collision-free wait and certify reverse
  inaccessibility. Record times, atom and spatial supports, motion assumptions
  and any unresolved intervals on a more sparsely sampled trajectory.
