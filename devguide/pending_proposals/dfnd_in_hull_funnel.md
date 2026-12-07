---
summary: Map which exposed landing patches have continuous near-wall access to a pocket and which admit successful excursions.
issue: https://git.uibcdf.org/MolI/topomt/issues/184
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

# Map wall-following access from an exposed shelf into a pocket inside the hull

## What

Inside one finite wet component, identify the shelf, an internal entrance and
a pocket core independently. For each landing patch ask whether the probe can
reach the entrance along the wall and how often it then reaches the core under
a specified walk.

## How

Clip free regions and face patches to the layer defined by probe radius and
wall distance. Recheck connectivity after clipping. Resolve detachment,
crossing the entrance, reaching the core and escaping to the ocean under
explicit stopping rules.
[Development plan](../DFND/feature_and_motif_development_plan.md#surface-approach-to-a-funnel-inside-the-hull)

## Why

A flat finite strip has a connected route from every landing, yet its analytic
chances of arrival at distances of one and two layer thicknesses are about
26.10% and 5.51% for a strip four thicknesses long.
[Finite strip and stopping rule](../DFND/probe_thermodynamics_and_kinetics.md#surface-approach-to-a-pocket-inside-the-hull)

## What was refuted

An unrestricted route to the core leaves open whether a continuous near-wall
approach exists and how likely success is from each landing.

## Scope and exclusions

The target observable is geometric access conditional on landing inside the
atomic-center hull. A claim about molecular adsorption or association would
require additional physical evidence.

## Acceptance criteria

- Freeze an independently characterized shelf-to-core fixture, one whose only
  approach requires detachment, and an open control without a pocket. Retain
  spatial witnesses or separation evidence.
- Recover the solvable strip and record the component, probe, layer thickness,
  landing law and competing outcomes with each map. Report the measured
  uncertainty and which landings remain unresolved.
