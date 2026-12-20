# A reserved transfer for junction localization

**20 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) · [Wet geometry, step 4](wet_feature_delivery.md#4-localize-structures-within-a-component)**

Freeze the [protocol and input](../../docs/content/benchlab/synthetic/unequal_arm_junction/protocol.md)
on top of `55992972`. Keep the current graph selector and the
mouth-anchored scan from the original Y. The new junction has arms
of 10, 7.5 and 5 Å at a displaced origin. The paired negative keeps
the longer two arms and fills the upward branch. The single central
voxel defines the reference extent for these comparisons.

## Evidence

The independent power-cell certificate finds one finite region per
system and confirms respectively three and two physical openings.
Occupancy of the lattice voxels by the expanded balls, strict
all-atom segment checks and blocked diagonal contacts support the
local cuts. After removing the central voxel, each remaining arm
leads to exactly one original outlet. Both backends give matching
strict graph digests and public assignments. The bend is a negative
control for terminal arm incidence. The terminal-triple rule
abstains on its two outlets. This specific result cannot qualify
blind branch detection from two mouths.

The first valid triple separator has four regions. Each thinning
order retains the same three. The graph estimates are within the
original 2.5 Å point and 4 Å farthest-witness tolerances. Their summed
missed and excess volumes are 1.036117 Å³ for the thinned cut. The
graph loses about 0.518058 Å³ of the reference voxel and adds nearly
the same amount from elsewhere. Report both terms even when their
difference rounds to zero.

The 0.5 and 1.0 Å spatial scans place three verified cap planes.
The connected reconstruction retains the construction point and
essentially the complete reference volume. With the thinned cuts its
excess rises to 2.733908 and 2.967508 Å³. The full volume intervals
separate the errors. Correct cap incidence permits a larger band,
because a cut can move outward within the same corridor without
changing its terminal opening. Spatial coverage and localization
error therefore give different rankings on the frozen target.

The [BenchLab observation](../../docs/content/benchlab/synthetic/unequal_arm_junction/observations_v1.json.gz)
contains both independent receipts, graph predictions,
all tested planes and scored intervals. Its SHA-256 is
`9b925acea4bd0845e0dfba3df28472799b071e18272e9789d459f525db678c30`.
The topology certificates can be regenerated. Only their identities
and the checked observations are required for routine replay of scores.

## Replay

Use the [study runner](../../devtools/benchlab/unequal_junction.py).
With a task-owned scratch directory, run one case and stage at a time
on a single CPU. Use the Python and optional Rust strict backends.

```bash
python -m devtools.benchlab.unequal_junction unequal_arm_junction reference "$scratch"
python -m devtools.benchlab.unequal_junction unequal_arm_junction prediction "$scratch" --backend python
python -m devtools.benchlab.unequal_junction unequal_arm_junction score "$scratch" --backend python
```

Substitute `matched_lattice_bend` for the negative control. For the Rust
comparison repeat prediction and scoring with `--backend rust` and the
offline locked companion. Both backends use the same section and
interval evaluator. The Ixtlilton reference stages took 47.3 s for the
junction and 45.4 s for the bend with peak RSS below 163 MiB.
The eight prediction and scoring stages together took 35.9 s and
peaked at 177 MiB. The recorded runs used Python 3.14.10, one CPU and
the limits in the protocol.

The 29 directed tests passed in 21.2 s elapsed and peaked at 338988 KiB
RSS. They replay the frozen predictions with both backends and
recompute the scores on the saved section boxes. Ruff, targeted mypy,
the offline development indexes and serial Sphinx HTML with warnings
treated as errors also passed.

## Decision

Retain the graph separator as a baseline and the spatial band as a
verified geometric description on these cases. The present scan has
missed its volume improvement criterion. Before trying another cut
selector, contrast the section transition of this lattice example
with a junction that has a narrowed arm and with the two physically
separated forks. A throat in an arm can move a section without
moving the bifurcation. Keep unresolved boundaries explicit.

## Controlled narrowing of the west arm

The [follow-up](../../docs/content/benchlab/synthetic/junction_with_narrow_arm/index.md)
enlarges four wall atoms without moving their centers. The independent
power-cell reference retains one finite region and three openings.
The modified balls miss the reference voxel and all original opening
faces. One ball extends into a hull face that was already fully
blocked. The restriction to opening faces was part of the checked
protocol before any native prediction.

At the modified layer the certified area is less than 2% of its
original value. The layer is 7.5 Å from the construction point.
Every tested section has one free piece and the axial corridors
stay connected. The six observed areas put the minimum at the
modified layer. At x = 0 the area bounds are unchanged.

Python and Rust match the new strict graph digest, cut candidates,
section planes and volume scores. The original and new mesh-dependent
graph digests may differ even when the separator is the same. Here
the terminal-triple prediction records agree and all six reconstructed
boxes agree with the original. The west cap stays at x = 0.5 Å.
The same error ranking persists on the unchanged reference voxel.

Use `python -m devtools.benchlab.narrow_junction_arm STAGE "$scratch"`.
Run `base-proof`, `reference`, `prediction` and `score` in order.
Repeat the final two with `--backend rust`. The baseline proof and
modified reference took 40.4 and 48.2 s on Ixtlilton. Prediction and
scoring took about 13 s per backend. The saved observation SHA-256 is
`ed1220f8b9cf5d11f227924e846a90b6997d6c979ce55bf1ef122e82674d724c`.

Keep the graph cut as the baseline. Compare the two nearby forks
before using this observation to qualify a rule for multiple
junctions. A narrow passage and a junction can have different support
even when both occur inside the same `Channel`.
