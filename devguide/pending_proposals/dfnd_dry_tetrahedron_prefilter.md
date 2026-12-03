---
summary: Test a cheap certificate for skipping dry tetrahedra before constructing the strict DFN.
issue: https://git.uibcdf.org/MolI/topomt/issues/158
status: open
opened: 2026-12-02
closed:
severity: medium
verification: measured
area: [dfnd, performance]
guard:
normative:
blocked_by: []
supersedes: []
---

# Early rejection of dry tetrahedra

## What

Test whether the strict DFN can save time by proving, before computing face
patches or interior regions, that expanded atomic balls cover a whole closed
tetrahedron. Coverage excludes a probe center from the interior and all four
faces. Keep the mesh IDs and face incidence and pass inconclusive cells to the
current classifier.

## How

Let `D²` be the largest squared edge length and `Rmin` the smallest expanded
vertex radius. At each point the barycentric-weighted mean squared distance to
the vertices is at most `3D²/8`. Thus `3D² ≤ 8Rmin²` certifies coverage under
strict positive clearance. A second certificate tests whether one expanded
vertex ball contains all four vertices. Both need only the six squared edge
lengths and four radii. The [proposal](https://git.uibcdf.org/MolI/topomt/issues/158)
gives the derivation.

## Why

An offline screen used exact squared lengths on the two frozen 1.4 Å
[protein inputs](../DFND/corrections/protein_pilot_2026_12_02.json).
To repeat it, use the selections in the
[protein pilot](../../devtools/benchlab/protein_shared_faces.py), verify the
received array hashes, and apply both tests to each nonflat mesh row using the
integer coordinates and squared expanded radii from `ProbeAtlas`. Check each
hit with `ProbeAtlas.regions`.
The table counts unique tetrahedra. The last column counts candidates already
rejected by the current exact power-center rule.

| Protein | Tetrahedra | Diameter test | One vertex ball | Either test | Also rejected by the power rule |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1CRN | 1,982 | 1,265 | 572 | 1,277 (64.4%) | 1,270 |
| 2LYZ | 6,466 | 3,892 | 1,618 | 3,913 (60.5%) | 3,898 |

The current all-atom classifier returned zero regions for every candidate.
Most of the potential saving comes from reaching the same decision earlier.
In one whole-frame timing per protein those candidates accounted for 0.13 s
of an 8.10 s query on 1CRN and 0.41 s of a 27.17 s query on 2LYZ at the
current interior classification stage. The placement of the filter matters
when estimating how much earlier work it can avoid. End-to-end speedup with
the filter enabled remains unmeasured.
[Whole-frame timings and timer boundaries](../DFND/corrections/protein_pilot.md#where-a-whole-frame-spends-time)

## What was refuted

Four impermeable faces alone do not prove a dry interior. The regular
tetrahedron can enclose an isolated habitable region.

## Scope and exclusions

Evaluate a prefilter for a fixed frame and probe under the strict DFND policy.
Additional atoms can only increase coverage. Reuse of edge lengths across
cells or probes requires identical frame coordinates and mesh identity.

## Acceptance criteria

Compare exact thresholds and contact, unequal radii, flat cells, external
blockers and the six-atom split passage. Check the graph, witnesses, public
features and memberships with the filter enabled and disabled. Replay available
independent certificates. Measure hits, overlap, overhead and repeated
single-core public-query times on the original tubes and both proteins,
including low-hit controls. Record the measured outcome even if the extra test
costs more than it saves.
