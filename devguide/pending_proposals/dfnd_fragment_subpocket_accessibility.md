---
summary: Measure the incremental value of DFND access for ranking experimentally occupied fragment subpockets.
issue: https://git.uibcdf.org/MolI/topomt/issues/191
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

# Does access help locate an observed fragment within a pocket?

## What

Given a parent pocket and at least two candidate subpockets on the receptor,
test whether a geometric access measurement improves the rank of the region
occupied by a fragment in a held-out experimental structure. The comparison
asks what DFND adds beyond subpocket volume and an existing detector score.

## How

The [2PK4 fixed-coordinate pilot](../../docs/content/benchlab/molecular/2pk4/index.md#probe-fit-at-the-deposited-ligand)
provides a control for reading known fragment-scale coordinates
on a selected protein. The held-out test below uses independently
chosen supports, receptor structures, pose assignments and baselines.

1. Select a reusable panel with independently resolved fragment poses or density,
   receptor identity and alignable coordinates. Generate the parent, candidate
   subpockets, supports and anchors without access to the test poses. Prefer an
   independent apo receptor. Report fragment-removed holo inputs separately
   because their geometry may already reflect binding. Verify alignment locally
   and retain exclusions, ambiguous assignments and candidate misses.
2. Freeze the spatial assignment rule before scoring, for example a stated
   fraction of mapped fragment heavy atoms inside each candidate. Allow a pose
   to occupy multiple children. A missing observation is unknown. The
   [occupancy contract](https://git.uibcdf.org/MolI/topomt/issues/39) concerns how
   to measure overlap once a pose is known.
3. Freeze the receptor-only score, candidate mapping and primary access
   measurement, for example the largest probe radius with a path from the
   exterior to a fixed interior anchor. Keep local fit distinct from escape.
   Compare volume alone, score alone, volume plus score, and that same model
   with access added. Apply identical candidate sets, training and evaluation
   splits. A parent-only score ties across its children. Choose a spatially
   resolved baseline where possible. AlphaSpace 2.0 is a candidate after checking
   coverage and scoring inputs in the original program.
   [Original method](https://pubmed.ncbi.nlm.nih.gov/31995373/) · [TopoMT adapter scope](../alphaspace2/overview.md)
4. A receptor-only rank is the same for every fragment offered the same pocket.
   If testing whether differently sized fragments favor different children,
   define a fragment size from information available before binding and give it
   to both models. Fix the size-to-probe rule on training data. Keep this test
   separate from the primary receptor-only comparison.
5. Hold out protein families, keeping related structures and repeat poses in
   the same split. Check external scorer training overlap where knowable and
   inspect fragment series overlap. Report candidate coverage before ranking.
   On covered events compare the within-parent rank of the first experimentally
   occupied candidate, using average ranks for tied scores. Aggregate within
   protein, then give a paired difference and uncertainty across held-out
   proteins. Predeclare a practically meaningful gain and the minimum independent
   coverage before opening the held-out labels.

## Why

Two subpockets of comparable volume can differ in how large a sphere can
reach them. Experimental fragment positions give an independent way to test
whether that difference contributes information. [Anchored escape study](dfnd_anchored_escape.md)

## What was refuted

An observed pose identifies a location under the experimental conditions.
It cannot establish the route taken to reach it. Whole-pocket detection
benchmarks ask a different question and do not supply within-pocket labels
by themselves. [Binding-site benchmark](https://pubmed.ncbi.nlm.nih.gov/39529176/)

## Scope and exclusions

Schedule this after the synthetic access controls and molecular data review.
Use fixed structures for the primary study. Shape, hydration, induced fit and
chemical interactions can all affect the observed pose. Affinity and ingress
kinetics would require their own measurements. No change to the public
`Topography` catalogue is required to ask the question.

## Acceptance criteria

Deliver the frozen manifest, split, definitions, score coverage and paired
comparison, including missed candidates and examples where adding access helps
or hurts. Report a gain, deterioration, a sufficiently precise null, or an
inconclusive result with its uncertainty. If qualifying data are insufficient,
record which evidence is missing and why the study cannot support a biological
claim. [Dataset provenance work](https://git.uibcdf.org/MolI/topomt/issues/122) · [Comparative findings](../comparative_findings.md)
