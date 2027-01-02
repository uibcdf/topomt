---
summary: Compare definitions of probe fit, escape and fragment-scale pockets against published methods.
issue: https://git.uibcdf.org/MolI/topomt/issues/188
status: open
opened: 2026-12-06
closed:
severity: medium
verification: inspected
area: [dfnd, benchlab]
guard:
normative:
blocked_by: []
supersedes: []
---

# What can another method tell us about the same subpocket?

## What

Identify the closest published operation for three questions a reader can ask
of DFND. Which sphere fits at a specified point? Which sphere can get there
from a specified exterior? Which part of a larger pocket is described at
fragment scale? Record the differences that survive a common definition of the
question. The [tool inventory](https://git.uibcdf.org/MolI/topomt/issues/54)
and the [MOLE source review](../DFND/mole_comparison_2026_11_07.md) supply starting evidence.

## How

| DFND question | First comparison | What to check |
| --- | --- | --- |
| Fit inside and access from outside | [Maňák's Voronoi construction](https://pubmed.ncbi.nlm.nih.gov/30932214/) and [Kawabata's cave pockets](https://pubmed.ncbi.nlm.nih.gov/31984193/) | Role of each probe, obstacles, exterior boundary, and whether the result describes a point, an entire region or its swept volume. Reuse the [grid-method study](https://git.uibcdf.org/MolI/topomt/issues/114). |
| Largest probe that reaches an anchor | MOLE or CAVER, starting with the existing [MOLE review](../DFND/mole_comparison_2026_11_07.md) | Compare the limiting radius along a returned route with the best achievable radius over all routes. Record the endpoints and which alternatives the search considers. |
| Local pocket or chamber at fragment scale | [AlphaSpace 2.0](https://pubmed.ncbi.nlm.nih.gov/31995373/) | Identify the spatial support of a β-cluster, the grouping and the input required for scoring. Test whether a DFND chamber covers the same physical location before comparing values. |

For each comparison, cite the original definition, identify the software version
and distinguish documented behavior from a replayed result. Record effective
atom radii, probe policy, units, and limitations on the domain of comparison.
A useful peer capability may suggest a control, a representation or a different
interpretation of a DFND result.

## Why

The [molecular starting panel](../DFND/static_molecular_panel_2027_01_01.md)
supplies a matched atom model, three kinds of aperture evidence and
known coordinates in an enclosed void, a channel and a ligand site.
Use the verified 2LYZ paths as lower bounds when comparing an
external route's limiting radius with the best radius from a
specified exterior.
The [2LYZ matched escape study](../DFND/lysozyme_escape_and_mole_2027_01_01.md)
now tests a pinned original MOLE build and bounds the optimal
escape at both sites independently. The study retains the
moved origins and the few conditions that returned a profile.
Extend the comparative work by observable and keep the
fragment-scale question under its own evidence criteria.

The [anchored fit and escape study](dfnd_anchored_escape.md) needs antecedents
against which its strongest claims can be tested. Existing two-probe approaches
already address the difference between fitting inside and accessing from outside.

The [five-system provider panel](../DFND/molecular_provider_panel_2027_01_01.md)
checks source identity against the shared OpenCASTp corpus and tests sampled
points on common carriers, at original mouth triangles and in fpocket pockets.
Continue from a matched observable when admitting a new provider or preparation.

The [twenty-system extension](../DFND/molecular_provider_expansion_2027_01_01.md)
evaluates original Pocketeer alpha-sphere centers and AlphaSpace2 beta sites
against the same DFND captures. Counts and point correspondences are available
for all admitted cases, while the complete spatial extent and the relation to
ligand occupancy retain separate acceptance criteria.

The [2PK4 exit comparison](../../docs/content/benchlab/molecular/2pk4/exit_comparison.md)
uses identical atomic radii and exact certificates to explain why two
OpenCASTp channels and one branched channel correspond to one DFND pocket.
It distinguishes interior mouth triangles, shared solvent-center paths
and the independently checked hull exit.

The [matched 2PK4 audit](../../docs/content/benchlab/molecular/2pk4/matched_regions.md)
checks global components and hull openings independently and repeats
the local test on each OpenCASTp boundary. For each protein-only
radius profile it compares both OpenCASTp modes on identical input.
Global connection, local pocket selection and ligand relevance remain
separate observables.

The [1STP transfer](../../docs/content/benchlab/molecular/1stp/matched_regions.md)
checks both OpenCASTp modes with each of the three radius profiles.
A fixed triangle at the biotin site changes permeability while the
surrounding region retains one connected hull opening. Keep the
local mouth boundary and the full receptor hull explicit in any
subsequent comparison of channel detection.

## What was refuted

A difference in terminology or a missing field in one adapter cannot establish
a new geometric observable. Equivalence under matched assumptions is still an
open question for the individual measurements above.

## Scope and exclusions

This is a bounded review of published operations. The
[two-gate study](../archive/dfnd_separated_gates_comparators.md) owns executed case
comparisons. New provider integrations and general novelty claims fall outside
this review.

## Acceptance criteria

Deliver a correspondence table with sources and comparable conditions, a shared
capability, a lesson worth bringing into TopoMT, and a discriminating control
for a suspected difference wherever feasible. Identify comparisons that remain
undecidable and why. Any claimed advantage needs the evidence required by the
[comparative findings protocol](../comparative_findings.md).
