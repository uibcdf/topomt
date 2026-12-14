---
summary: Bound disjoint probe-center volumes and propagate their uncertainty to chamber weights and entropic free-energy differences.
issue: https://git.uibcdf.org/MolI/topomt/issues/182
status: partial
opened: 2026-12-06
closed:
severity: medium
verification: measured
area: [dfnd, benchlab, validation]
guard: tests/test_junction_profiles.py::test_y_profiles_reproduce_fine_and_grouped_weights_from_original_evidence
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

## Configurational weights on the three-arm tube

At 2.4 Å, the 85 wet carriers of the frozen Y have one local region each.
Clipping the all-atom power cells to their disjoint tetrahedral interiors
gives positive volumes for all 85. The independent whole-hull integral and
their sum enclose 78.710772 Å³ to the displayed precision. Their combined
interval is narrower than $3.2\times10^{-29}$ Å³ for the received binary64
model. Both integrations use the same analytic face primitive. The octant
of a sphere in a right tetrahedron provides a separate closed-form control
for the integral and for subdivision.

The original regions and their 71 depth groups give identical equilibrium
weights on all 16 nearest-mouth layers. The region of greatest first-exit
entropy (50) has a higher configurational free energy than the origin
region (20) by 1.176683 $k_BT$. The matched-entry log visit ratio for that
pair is 0.405465. The split-carrier and atomic wall-area controls remain
open. [Executed case and profile notebook](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#where-does-a-probe-have-room-at-equilibrium)

For the next comparison, fix equal-width spatial sections along a named
arm using its independently known axis. Cross-reference each section with
the original regions. A large tetrahedron can dominate one hop bin. A
persistent constriction in spatial sections and measured reactive paths
between specified mouths would give a stronger interpretation of a peak.

From the repository root, run
`python -m devtools.benchlab.junction_profile_study /tmp/y-profiles.json`
to reproduce the JSON from the frozen graph, walks and original PDB.
On Ixtlilton in `MolI_dev@3.14` the bounded one-core replay took 208.23 s
elapsed, 192.05 s user CPU and 150,796 KiB peak RSS. It reproduced the
retained JSON byte for byte. Each reported local interval rounds outwards
at 128 binary fractional bits in nm³ before taking sums and logarithms.
This keeps the certificate readable even when unrelated exact clipping
fractions give an aggregate denominator thousands of digits long.

## Split carriers and fixed boxes

The [staggered chamber](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/branch_measures.md)
now exercises 377 local wet regions across five meshes. Thirteen
tetrahedra split into two or three components each. An independent
volume check on each such tetrahedron locates the open witnesses
bijectively and reproduces all 36 regional contributions within
outward bounds. The producer and verifier share elementary integration
primitives. The verifier constructs its own regions and volumes
without the DFN labels.

For a clipped integration, use the free radial wedges of each
clipped power cell but locate their owners on the **original**
tetrahedron. An empty intersection has zero volume. Check the sum
against the unsplit integral and the global partition against the
full domain. A two-mouth tube control bisects a split carrier and
rejects a duplicated witness. The chamber experiment stores both
the complete and clipped open volumes separately from the earlier
larger-probe launch weights. See [replay and interpretation](dfnd_channel_junctions.md#free-volumes-and-crossing-areas-on-the-same-five-meshes).
The measured volume of a projected target can change even at fixed
steric access. Keep the chamber-weight criterion tied to a fixed
spatial definition. The wall-area study remains open.

Next reuse the [paired throat experiment](../DFND/spatial_characterization_itinerary.md#1-divide-a-wet-region)
to compare left and right weights at each fixed radius across both
meshes. Use the entire finite free volume as the common denominator
for that radius. At separation explicitly declare a preparation that
includes both sides. [Spatial inputs to the probe studies](../DFND/probe_thermodynamics_and_kinetics.md#spatial-inputs-from-the-dfn)
distinguish this calculation from assigning visits to part of a node.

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
