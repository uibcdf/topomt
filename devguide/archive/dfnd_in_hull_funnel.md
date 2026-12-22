---
summary: Map which exposed landing patches have continuous near-wall access to a pocket and which admit successful excursions.
issue: https://git.uibcdf.org/MolI/topomt/issues/184
status: resolved
opened: 2026-12-06
closed: 2026-12-22
severity: medium
verification: measured
area: [dfnd, benchlab, validation]
guard: tests/test_surface_shelf_to_core.py::test_shelf_fixture_preserves_distinct_capture_outcomes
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

## Resolution, 22 December 2026

The [BenchLab panel](../../docs/content/benchlab/synthetic/surface_shelf_to_core/index.md)
uses an attached shelf and core, a detached bank and a filled flat control.
The independent power-cell verifier places all valid ports in one finite wet
component. Exact segment checks and the strict DFN agree at both radii.
Two sampled wall-following routes in the attached control cross the
supplied internal entrance. The detached core is reachable above the
floor, but the separating plane excludes a route within a 0.5 Å layer.
A 0.9375 Å layer lies beyond this separation certificate and remains
unresolved. The nominal core support of the flat variant is occupied.

The map records entry, capture, detachment, ocean escape and recrossing
under equal weight per verified spatial path. A landing at the middle
has probabilities 2/7 of reaching the entrance and 2/21 of reaching the
core in the attached control. The two side starts have probabilities
3/7 and 1/7. Finite propagation independently checks the harmonic
probabilities and exit-weighted transition counts. The 48-cell strip
control differs from the analytic probabilities by at most
`1.04e-5`. Scope is the declared landing squares, entrance and paths.
The model assigns neither adsorption probabilities nor diffusion times.

The six Python and Rust profiles reproduced the same archive byte for
byte with SHA-256
`844ea21b681c8f38d39e141f95dd3a3fdd1f2a1a1cea900dcb6e65383f5bdd9d`.
On Ixtlilton in `MolI_dev@3.14`, elapsed times were 22.44 and
21.94 s with peak process RSS 184,964 and 185,548 KiB respectively.
Each replay used one worker and one numerical thread. The 15 focused
tests passed in 15.61 s, verifying the new fixture, analytic strip,
attribution, previous wall and walk controls and report indexes.
The strict Sphinx build of `bd01929c` verified 555 HTML pages and
246,138 local links with notebook execution disabled. The generated
download matches the checked archive.
