---
summary: Bound disjoint probe-center volumes and propagate their uncertainty to chamber weights and entropic free-energy differences.
issue: https://git.uibcdf.org/MolI/topomt/issues/182
status: resolved
opened: 2026-12-06
closed: 2026-12-22
severity: medium
verification: measured
area: [dfnd, benchlab, validation]
guard: tests/test_probe_equilibrium.py::test_shell_free_energy_tracks_fit_across_closure_and_loss_of_fit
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
pair is 0.405465. The following controls extend the split-carrier
evidence. Atomic wall areas remain open. [Executed case and profile notebook](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#where-does-a-probe-have-room-at-equilibrium)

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
larger-probe launch weights. See [replay and interpretation](../pending_proposals/dfnd_channel_junctions.md#free-volumes-and-crossing-areas-on-the-same-five-meshes).
The measured volume of a projected target can change even at fixed
steric access. Keep the chamber-weight criterion tied to a fixed
spatial definition. The wall-area check was still open at this point.

## Two sides of the same throat, 2026-12-14

The [paired throat experiment](../pending_proposals/dfnd_channel_junctions.md#dividing-one-wet-region-2026-12-14)
compares two meshes of each tube at three radii. For uniform
preparation on **all** free positions in the finite hull at a
given radius, $p_L=V_L/(V_L+V_R)$ and
$(F_L-F_R)/(k_BT)=\ln(V_R/V_L)$. Both rooms are populated
even after separation. Each has strictly positive volume. The
[notebook](../../docs/content/benchlab/synthetic/two_chamber_tube/inspect_throat_volumes.ipynb)
propagates the ratio bounds through the logarithm with outward
rounding. The [regression](../../tests/test_throat_volumes.py)
also uses the Y study's log-ratio routine. For each probe the
intervals from both direct integrations, both reference pairs
and the common weights intersect.

| Tube | Probe sample | Left fraction | $(F_L-F_R)/(k_BT)$ |
| --- | --- | ---: | ---: |
| Narrow interval | Start | 0.065385984 | 2.65982570 |
| | Lower | 0.060200657 | 2.74798313 |
| | Upper | 0.060200565 | 2.74798475 |
| Throat first | Start | 0.067105276 | 2.63202969 |
| | Lower | 0.061845059 | 2.71928291 |
| | Upper | 0.061843566 | 2.71930864 |

The small changes in these weights across closure coexist with
a loss of all interior paths between the rooms. Splitting one
node's volume between spatial bins does not determine the first
hit of a bin by a walk on the original graph. Keep the
[preparation and stopping rule](../DFND/probe_thermodynamics_and_kinetics.md#spatial-inputs-from-the-dfn)
explicit.

## Expanded-sphere walls, 14 December 2026

The [flux calculation](../DFND/opening_shape.md) resolves wall area
by source atom and adjacent component. It passes equal and unequal
sector ratios, volume loss integrated over a disjoint interval and
an independent check of three partially buried quarter caps at each
vertex of a cube. The [well, groove and tube](../../docs/content/benchlab/synthetic/surface_groove/opening_shape.md)
retain the two separate well components and their atoms. At this point the
overlapping tetrahedron and volume response through changes in connectivity
were still pending.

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

## Resolution, 22 December 2026

The [shell replay](../../tests/test_probe_equilibrium.py) reads the three frozen
all-atom reference receipts at 1.4, 3.0 and 5.0 Å and checks their model
identity before rebuilding each strict graph. The public center volumes
agree with the reference bounds. The sealed-to-open volume ratio is
0.08194866, giving a configurational change of +2.501662 in units of
`kBT` and an entropy change of −2.501662 in units of `kB`. The sealed
component has positive fit volume and zero ocean-accessible volume.
At 5 Å fit is exactly zero. A bounded interval touching zero remains
distinct from proved zero in the ratio checks.

The [subdivision panel](../../tests/test_throat_volumes.py) verifies two
physical chambers on each of two meshes, including a case that divides one
wet node between the chambers. Both positive weights and their log ratio
agree across the mesh pair. The [moving wall checks](../../tests/test_feature_moving_wall.py)
match the volume decrease through sphere overlap, sealing and final loss
of fit. The [unequal-radius and per-region checks](../../tests/test_feature_wall_areas.py)
retain the original atom IDs, and the [localized wall checks](../../tests/test_feature_slab_boundary.py)
preserve ownership on clipped belts and a selected lattice lane.

The 26-test equilibrium panel on Python 3.14 passed in 49.03 s, with
194,308 KiB peak RSS. The acceptance applies to uniform hard-probe positions
in the tested finite supports. Chemical characterization and transport
remain separate follow-ups.
