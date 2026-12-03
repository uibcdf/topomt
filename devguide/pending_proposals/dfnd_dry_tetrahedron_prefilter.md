---
summary: Test a cheap certificate for skipping dry tetrahedra before constructing the strict DFN.
issue: https://git.uibcdf.org/MolI/topomt/issues/158
status: partial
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
current classifier. Each certified tetrahedron remains a node of the dry
graph. Solid-side convexity studies need its atom support, dry neighbors,
boundary contacts and depth.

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
when estimating how much earlier work it can avoid.
[Whole-frame timings and timer boundaries](../DFND/corrections/protein_pilot.md#where-a-whole-frame-spends-time)

### Paired protein timings

We inserted both exact tests immediately before the interior classifier. Face
planes were already available. Squared edge lengths were reused within each
frame. Each mode ran three times in a fresh process using the same Rust
clipping extension and one CPU. The table gives median time for the complete
public query, including the cost of attempting the filter on every solid row.

| Protein | Filter off | Filter on | Time saved | Dry nodes | Dry shared-face edges | Dry banks |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1CRN | 8.07 s | 7.97 s | 1.3% | 1,839 | 3,571 | 1 |
| 2LYZ | 28.30 s | 27.10 s | 4.2% | 5,781 | 11,165 | 3 |

Individual timings overlapped on 1CRN. All twelve queries agreed on the
wet graph, rational witnesses and public feature identities. A separate
check in both modes on each protein verified every dry node's atom quadruplet
and face adjacency, the complete dry banks, interfaces, depths and motifs.
Their dry-graph digests matched. The small measured gain supports keeping
this placement experimental. A test early enough to avoid additional mesh
preparation still needs its own comparison.

With the filter active, all 183 catalog partitions matched their independent
reference. Only one triggered an early discard. On all six original tube
profiles, the unfiltered graph matched the independently checked BenchLab
record. Enabling the filter preserved the complete scientific graph, public
identities and dry-bank evidence. The [two-tube comparison](../../docs/content/benchlab/synthetic/tube_reference_comparison.md)
shows the dry-side results alongside the accessible channels.

Run `python -m devtools.benchlab.dry_prefilter --system 1crn --rust-library "$dfn_clip"`
and repeat with `--with-filter`. Select `2lyz` for the larger case. The driver
checks both graph views against the [timings and source identities](../DFND/corrections/protein_dry_prefilter_2026_12_02.json).
The [dry topology chapter](../../docs/content/dfnd/dry_topography.md)
describes how to inspect the retained banks.

The [serial geometry study](../archive/dfnd_serial_geometry.md#effect-of-the-dry-cell-filter)
checked which current diagnostics a prefilter would still need to compute.
Of 1,277 certified dry cells in 1CRN, 807 report positive bare residence and
957 report at least one positive local gate. The corresponding counts for
2LYZ are 2,653 and 3,011 of 3,913. These probe-independent quantities must
be computed wherever the complete raw and public result exposes them.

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
features and memberships with the filter enabled and disabled. Verify the same
dry node IDs, atom quadruplets, shared-face edges, bank membership, interfaces,
depths and motifs. Exactly flat rows keep their mesh incidence separately.
Replay available independent certificates. Measure hits, overlap, overhead and repeated
single-core public-query times on the original tubes and both proteins,
including low-hit controls. Record the measured outcome even if the extra test
costs more than it saves.
