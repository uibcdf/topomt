---
summary: Qualify equal-patch and free-area walks on the strict DFN, including coplanar overlaps, parallel passages and sealed regions.
issue: https://git.uibcdf.org/MolI/topomt/issues/183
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

# Measure probe escape and transit in graph steps from free face patches

## What

Construct absorbing walks on the strict wet regions using an explicit entry
law, competing exits and a declared rule for each physical passage. Measure
hitting probabilities, visits, waiting and successful transit in jumps.

## How

Keep ordinary shared-face patches, common free pieces across opposite
triangulations and hull exits distinguishable. Enumerate each crossing once,
retain parallel passages and solve the transient system after classifying
destinations and closed classes.
[Development plan](../DFND/probe_thermodynamics_and_kinetics.md#kinetics-from-a-node-to-a-basin)

## Why

The frozen pinhole case has 82 wet regions, 125 patches and no coplanar seams
at 1.0 Å. From its origin, the small-exit probability changes from about
30.74% to 3.35% when free area replaces equal patch weights.
[Frozen walk and replay](../evidence/dfnd_absorbing_walk_v1/README.md)

## What was refuted

A single unweighted entry per neighboring region discards parallel passages.
The existing pinhole pilot cannot test overlap accounting because it has no
seams.

## Scope and exclusions

This study reports steps and event probabilities. Assigning physical time
requires a separately validated transport model.

## Acceptance criteria

- Reproduce the interior and two mouth-entry pinhole results. Check analytical
  symmetry, coplanar opposite diagonals, parallel passages and the free area
  of a known aperture.
- Check linear solutions against independent propagation or sampling with
  stated error. Include sealed, unreachable and successful transit outcomes,
  with an undefined conditional time for zero success.
