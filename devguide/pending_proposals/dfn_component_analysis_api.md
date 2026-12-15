---
summary: Standardize depth, passage and path-ensemble measurements on an original strict wet DFN component.
issue: https://git.uibcdf.org/MolI/topomt/issues/194
status: partial
opened: 2026-12-08
closed:
severity: medium
verification: measured
area: [dfnd, api, benchlab]
guard: tests/test_dfn_component_analysis.py::test_original_depths_and_absorption_match_the_existing_public_channel_query
normative:
blocked_by: []
supersedes: []
---

# Public component analysis

The [public entry point](../../docs/content/dfnd/component_analysis.md) selects
one strict wet component of a particular result. A registered feature, a
registered wet component and the integer strict ID lead to the same region
graph. The analysis owns detached crossing counts, preserves parallel
patches and counts each seam once. DFND retains the physical coordinates.
Exploring the graph adds no catalog motif.

| Method | Executable contract | Next scientific question |
| --- | --- | --- |
| Bottom-up | Original memberships, peak plateaus, cumulative cuts and contacts. BenchLab and the public entry share one sweep. | Which groups delimit an interior arm? [#179](https://git.uibcdf.org/MolI/topomt/issues/179) |
| Ordinary walk | Discrete absorbing probabilities and seedable samples with optional paths, visits and conditional hop histograms. | Qualify area weighting and further first-passage observables. [#183](https://git.uibcdf.org/MolI/topomt/issues/183) |
| Fugitive walk | Nondecreasing or nonincreasing distance to a mouth including level steps. Reachability distinguishes a closed trap from budget censoring. Uphill pruning is explicit. | Which corridor assignments persist across directions and controls? |
| Configurational profile | Dimensionless relative free energy from supplied equilibrium weights. A separate operation measures terminated-walk visit surprisal. | Certify automatically obtained weights and their intervals. [#182](https://git.uibcdf.org/MolI/topomt/issues/182) |
| Maximum caliber | Complete two-exit prior, imposed exit fractions, path multipliers, unchanged within-class duration laws and posterior mean hops. | Independent fit and hold-out observations, sensitivity and further constraints. [#186](https://git.uibcdf.org/MolI/topomt/issues/186) |

The [wide-window case](../../docs/content/benchlab/synthetic/channel_with_wide_blind_side_arm/index.md)
uses the public tree on both states. The Y and bend compare first-exit
fields with the existing channel operation. A closed wet component admits
a configurational profile given weights. Its ocean depth is undefined.
A physical clock has its own [qualification](dfnd_probe_diffusive_clock.md).

## Read nearest-opening depth through Topography, 2026-12-14

[The new parent query](../DFND/feature_depth_and_sections.md) reuses
the original crossing kernel and breadth-first distances. It handles
enclosure, neutral features with physical openings, pockets and
channels. It returns every deepest tie and the registered mouth ID
when available. The [public reader](../../docs/content/user/reading_topography.md)
uses two voids and one pocket in the same result. Keep the remaining
component analyses and #194 open.

Keep readouts tied to their frame, probe, component and source attribution.
Preserve sample sizes, seeds and budgets. Future walk laws should identify
their injection, transition and absorption rules and pass an independent
control. Graph-derived motif candidates retain their separate scientific
registration process.
