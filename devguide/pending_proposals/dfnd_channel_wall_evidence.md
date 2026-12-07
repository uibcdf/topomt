---
summary: Evaluate which wall and exposure observations justify native catalogue names on the paired cubic lattices.
issue: https://git.uibcdf.org/MolI/topomt/issues/180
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

# Which walls make a passage a channel?

Stage 4 of the [development plan](../DFND/feature_and_motif_development_plan.md#4-measure-local-exits-and-lateral-enclosure)
defines the local-exit and wall measurements. Stage 6 brings their evidence
back to the catalogue decision for the paired cubes.

## What

Two regions can share the same exterior connectivity and have different shapes.
The paired cubic lattices let us ask what positive evidence supports a laterally
enclosed passage and how a reader should discover a physical opening when the
catalogue labels its region as exposed. This is the decision paused for
maintainer review in the [BenchLab checkpoint](../DFND/notebook_laboratory_checkpoint.md).

## Why

| At a probe radius of 0.4 Å | Strict free regions / connected hull openings | Nonpermeable boundary carrier faces | Registered result |
| --- | --- | ---: | --- |
| [Regular lattice](../../docs/content/benchlab/synthetic/pathological_perfect_cube/index.md) | 1 / 49 | 0 | One neutral `Percolating`, no `Mouth` children |
| [Displaced lattice](../../docs/content/benchlab/synthetic/pathological_jittered_cube/index.md) | 1 / 49 | 19 | One `Channel` with 49 `Mouth` children |

At this radius 48 openings correspond to individual lattice windows. The
exposed sides share the remaining opening. The reference matches these windows
spatially in both structures. At 1.4 Å both lattices retain a single opening
and both yield a `Pocket` with one `Mouth`. [Current classification rule](../../docs/content/dfnd/classification.md)

## How

Start from the certified region and patch incidence. For a candidate passage,
compare the spatial arrangement of walls around successive positions on a
verified route. For example, measure the directions in a local cross-section
that meet a lateral wall within a stated distance and the length over which
that coverage persists. Record how the section, atom-ball boundary and length
scale are defined. Inspectable atoms, wall contacts and exterior patches can
locate the measurement. Carrier counts or full triangle areas alone do not
measure this coverage.

The [local exit measurement](../DFND/component_motifs.md#where-are-the-exits-and-which-paths-depend-on-a-throat)
asks which stretches can reach an opening within their own neighborhood. This
gives a way to test for a distributed upper exit in a valley and terminal
exits in a tube, even when both allow all fitting probes to escape.

The [straight tube](../../docs/content/benchlab/synthetic/straight_tube_narrow_dense/index.md)
supplies an independently traversable, two-ended passage. The
[upward-open groove](../../docs/content/benchlab/synthetic/surface_groove/index.md)
supplies a laterally extended depression with an upward exit. The cubes test
whether a proposed descriptor can distinguish many windows from many tubular
arms. Lateral enclosure at a fixed probe radius and loss of *every* escape
route as the probe grows are independent observations. [Anchored escape study](dfnd_anchored_escape.md)

## What was refuted

Matching all opening counts and locations establishes exterior incidence.
It does not establish equal local relief. Conversely, the change from zero to
19 blocking carrier faces explains the different public names under the current
rule but leaves the spatial arrangement of the walls to be measured.

## Scope and exclusions

Evaluate the topological family, morphological evidence and registration of
`Mouth` children independently. Keep every physical opening discoverable with
its owning component and contributing patches. A provisional shape observation
can remain on its parent. Giving it a separate public identity requires its own
localized support and an admitted relation. [Topography contract](../topography_conceptual_contract.md)

## Acceptance criteria

Compare both cubes and the contrasting controls on declared supports, with
units and uncertainty. Present the evidence for retaining the present rule,
refining it or leaving morphology undetermined. State what a reader can
recover about openings in each outcome. Review the alternatives with the
maintainer before changing a detector, a promotion rule or a frozen result.
[DFN resources and related studies](../DFND/component_motifs.md)
