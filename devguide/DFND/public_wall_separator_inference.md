# Infer wall separators and qualify wall-pass motifs

**21 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179)
and [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**

`Topography.infer_feature_wall_separators` takes a registered
strict wet parent, a sweep normal and a lower and upper position for
each of two basin tracks. It proposes the separator from the parent's
geometry. The [reader example](../../docs/content/user/reading_topography.md#find-the-wall-from-two-basin-tracks)
uses the raised wall. The [explicit-plane query](public_wall_events.md)
supports comparisons with a known separator and uses the same event
and section calculations.

## Admission and evidence

1. Verify strictly free straight tracks in the captured parent. Two
   anchors already connected on the base section give unavailability
   of a separating wall for this window, with reason
   `already_connected_at_base`.
2. Admit centers whose expanded spheres reach the window and have
   a positive lower bound on wall area for the parent. Propose planes
   from noncollinear triples. Also use pairs with the sweep direction
   to recover perpendicular walls supported by a coplanar row.
   Canonicalize the plane by its normal, oriented from the first track
   to the second. Preserve every in-plane source from its proposals.
3. Require opposite sides along both tracks. The candidate atoms'
   expanded spheres must cover the entire chord of the lower
   section. The exact clipped power skeleton tests this coverage.
   The wall events and free-gaps measurements use all expanded
   spheres. Admit each candidate whose gap reaches both anchors at a
   sampled level. Retain all admitted alternatives with their evidence.
4. A supported wall join pairs a nondegenerate opening with a
   sectional gap reached by the two previously separate anchors.
   At its gap witness, solve the segment–sphere intersections up
   to the hull in both transverse directions. Require the first
   contacts, uniquely ordered by their bounds, to be the same two
   source atoms that limit the event. Require positive wall area
   from both atoms on the wet regions incident to the gap witness.
   Match events and gap witnesses one to one by their atom pair.
   Tied events with distinct supported pairs keep both motifs.

With a single admitted separator, the qualified joins are returned as
wall-pass motifs on the parent. Each motif retains its separator,
Cartesian bounds, height interval and native gap and wall support.
An ambiguous collection keeps each plane's local evidence for review.
The registered topographic features and their relations are preserved.
`max_triplets` bounds the complete search, including a receipt of the
requested number of pairs and triples. The default limit of 4,096
triples admits up to 30 eligible wall atoms. A search over budget
reports `unresolved` before enumerating planes.

## Synthetic controls

| Control | Result |
| --- | --- |
| [Raised wall](raised_wall_pass.md) | Infers `x = 0` from atoms 5, 6 and 7. The northern event at 2.94852 Å qualifies as a motif on atoms 6 and 7. The southern gap at 3.07451 Å is a second local passage with the basins already connected in the preceding sample. |
| [Symmetric floor](surface_wall_sweep.md) | The perpendicular row proposes the center wall. Two openings at the same height qualify as separate motifs with distinct limiting atom pairs. |
| [Inclined and mixed walls](oblique_separator.md#infer-yaw-and-lean-together) | Recovers the gentler inclined wall and both frozen mixed planes, including the reserved opposite yaw and lean. The gentler wall retains the reclosure and reopening involving atoms 7 and 17. |
| [Paired overhangs](oblique_separator.md#two-equally-ranked-physical-walls) | Keeps the two planes at ±2.5 Å given only the outer tracks. Both have localized openings. The result for selection of one wall is ambiguous. |
| [Detached banks](interior_wall_join.md) | Keeps two local walls at ±3.75 Å that open above the banks. The independent 0.5 Å wall-layer test separates the banks. An outer route can cross both local walls at a higher level. The result is ambiguous and retains the local evidence. |
| [Changing footprint](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/switching_footprint.md) | Infers the yawed and leaning plane and retains the exact, covered hull corner at 3.125 Å. |
| [Same-basin witnesses](oblique_separator.md#transfer-to-off-center-basin-witnesses) | Their base section connects, in agreement with the independent slab. The search exits before wall area measurement. |

Detached banks and paired columns illustrate different meanings of
sectional and surface evidence. Two local separators can both be valid
above the floors. Inferring a single continuous wall between the chosen
basins needs further support. The registered coplanar wall-layer test
remains available for that question.

## Qualification and remaining review

The [regression tests](../../tests/test_feature_wall_separator_inference.py)
read the independent controls, verify atom-supported motifs and
inspect the unchanged wet and dry state and feature records.
The inference uses the supplied basin tracks and window. Automated
choice of these inputs, curved walls, and transfer to large molecular
supports have their own qualification scope.

### Cost and backend agreement

Ixtlilton, `MolI_dev@3.14`, one CPU and one numerical thread,
with SciPy/Qhull for every capture. Times for the optional search
are medians of three queries per backend. The capture includes
strict mesh and graph construction. Registration took 0.8–1.5 ms
on these controls. Both clipping backends returned equal
scientific fields and preserved the full saved wet and dry keys
and feature records. Attribution envelopes identify each run.
The isolated Rust companion has SHA-256
`9b250c00b309b999c4c84cae6e409c9fcfd4875c00614ff8859fcc54676f1069`.

| Control | Eligible wall atoms | Triples | Motifs | Capture Python / Rust (ms) | Inference Python / Rust (ms) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Raised | 13 | 286 | 1 | 126.5 / 59.3 | 703.7 / 719.8 |
| Symmetric | 13 | 286 | 2 | 86.5 / 55.9 | 804.7 / 742.8 |
| Mixed | 14 | 364 | 2 | 109.2 / 79.3 | 1245.2 / 1497.0 |
| Reserved mixed | 14 | 364 | 2 | 123.8 / 69.8 | 1529.8 / 1299.2 |
| Paired | 14 | 364 | 0 | 125.2 / 74.4 | 1263.1 / 1209.6 |
| Detached | 16 | 560 | 0 | 108.4 / 69.4 | 953.5 / 974.4 |
| Changing footprint | 3 | 1 | 1 | 77.1 / 55.5 | 527.4 / 516.0 |

The process peaked at 183,460 KiB RSS across capture and both strict
backends. The optional inference includes the positive-area wall
measurement, proposal search and event readback.

### Verification

The 84 focused tests passed on the two strict backends, including
the original sectional queries and the independent wall controls.
Ruff, targeted mypy and the two developer-guide indexes passed.
The wheel from `9d50f4b2556e4f3296d14e61c5b127ea9098ccd2` passed
the 15 selected inference and reader tests. The five changed
runtime modules matched the checkout bytes. Wheel SHA-256
`4a161a31991e9c0061e7fb64796fc22345b931c7a716337b4a4f79e20b876179`.
The isolated build used Versioningit 2.3.0 from the existing
auxiliary development environment. Its generated version module
accounts for the wheel's `.dirty` suffix.

The same source commit passed the strict serial Sphinx build and
the local navigation check covering 549 pages and 240,287 links.
Notebook execution was disabled for HTML. The user example passed
in the focused and installed-package tests. Full-suite and release
qualification retain their separate checkpoints.

### Geometric plan closeout

This closes the supplied-track wall-inference checks inside stage 6.
The [geometric plan](feature_and_motif_development_plan.md#6-review-and-deliver-each-result)
retains the capacity-peak and throat localization controls and the
[catalogue and relations review](taxonomy_architecture_decision.md#evidence-for-the-catalogue-review).
