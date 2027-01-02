# Mouth charts, local shape extents and the molecular pilot

31 December 2026. Follow the [static route](../topography_implementation_route.md#complete-the-static-dfnd-to-topography-flow) and the [reserved transfer protocol](mouth_charts_transfer_protocol.md). The runs use `MolI_dev@3.14`, strict Python DFND and SciPy/Qhull with one worker and one numerical thread.

**1 January 2027.** The [first matched molecular panel](static_molecular_panel_2027_01_01.md)
supersedes the coverage snapshot below for current planning. It
follows completion of the synthetic catalogue and retains these
three earlier receipts as fixed controls.

| Handoff | Evidence available | Acceptance that remains |
| --- | --- | --- |
| Irregular and folded mouth support | The [pentagonal roof](../../docs/content/benchlab/synthetic/tapered_oblique_trench/inferred_windows.md#transfer-to-a-pentagonal-mouth-face) recovers the clearance-checked course. The opening with three hull charts in `edge_cavity` has two witnessed fold crossings at 1.1 Å. At 1.4 Å it has one chart. The thin tube has two possible starting openings. | The [two crease sections](fold_section_protocol.md) qualify local width, depth bounds and short inward continuations. A whole course still needs continuous support. Keep distinct mouth choices visible. |
| Local versus whole shape | Both layouts recover the full middle half of both independent clear prisms. The narrow end stays outside the groove and the elbow stays in the remainder. In the [standalone slotted controls](../../docs/content/benchlab/synthetic/slotted_trench/whole_shape_admission.md) even an unambiguous shape along the strip leaves 21–22% of the parent outside the original slab. | Require evidence covering the full connected extent for a standalone shape assignment. A pocket with a qualified approach and delimited interior has its own dominance and access tests. |
| Public readback | [`get_feature_shape_extents`](../../docs/content/user/reading_topography.md#how-much-of-a-pocket-has-each-local-shape) reads explicit measured partition claims from the feature ID, including competing and unassigned volumes, captured opening IDs and source carrier atoms. The pentagonal case exercises the public query live. | Continue to qualify wall roles and localized feature relations independently when admitting new shapes. |
| Static synthetic checks | The [matched separated-gates replay](../../docs/content/benchlab/synthetic/separated_gates/index.md#where-do-the-original-detectors-find-pockets) verifies passage and separation and locates both original detectors' supports. The dry-relief and mixed-interface tests cover positive-area relief, direction competition, disjoint participant footprints and unqualified contact. The [updated inventory](static_projection_gates.md#benchlab-and-catalogue-inventory) identifies the tracked inputs. | The [source review](static_projection_gates.md#benchlab-and-catalogue-inventory) accounts for all 27. Twenty-three distinct profiles still need studies. General dry discovery, mixed incidence and package qualification retain separate gates. |
| Molecular pilot | [2PK4](../../docs/content/benchlab/molecular/2pk4/index.md) has 13 openings, of which three are planar. [1CRN](../../docs/content/benchlab/molecular/1crn/index.md) gives one exact common-carrier registration. [2LYZ](../../docs/content/benchlab/molecular/2lyz/index.md) gives two inner mouth anchors with a certified path between them inside the hull and a certified path from each to one common hull patch. | Broader comparisons require explicit correspondence of measured quantities, atomic wall roles and molecular evidence. |

**Probe correction, 31 December.** The frozen protocol listed 1.4 and
1.6 Å. The driver read the [independent profiles](../../docs/content/benchlab/synthetic/edge_cavity/reference_v1.json)
at 1.1 and 1.4 Å. Both archived datasets have those radii and the same
hull model digests. The 1.6 Å cut was never measured in this transfer.
Keep the [original protocol](../design_archive/dfnd/mouth_charts_transfer_protocol_v1.md)
with its original hash for the replay. The current instructions identify
the measured pair. The [regression test](../../tests/test_folded_mouth_frames.py)
checks the published table against both receipts and the source models.

The three molecular controls qualify those particular replays. The result on 2LYZ explains how the two counts can coexist on the declared rigid-sphere model. The direct chord collides. The first polyline from the graph's direct crossing sequence also lacked clearance. Using two independently cleared paths to one hull patch gave a route that could be moved strictly into the hull and checked again. Full volume agreement and biological interpretation are separate questions.

The pentagonal study took 211 s wall time and peaked at 309 MiB.
The 1CRN, 2LYZ and 2PK4 replays took approximately 8, 26 and 13 s
respectively, with a maximum peak of 430 MiB across the three runs.
OpenCASTp was imported through a temporary tracked source export of
`a5422a58f834b75d61711a02c2b76d03c849e967`. The prepared coordinates,
radii and original indices have a shared digest within each comparison.
The 745-site 2PK4 aperture inventory identifies the packaged
CASTp archive by hash.

The directed Python 3.14 panel passed 84 tests. Repository Ruff,
formatting, scoped mypy and both offline indexes passed. The
strict Sphinx HTML build with notebook execution disabled verified
that all five downloadable receipts and the three molecular source
archives match the tracked files. Full CI and installed support
qualification remain separate checkpoints.

| Receipt | SHA-256 |
| --- | --- |
| [Mouth charts and public readback](../../docs/content/benchlab/synthetic/tapered_oblique_trench/mouth_charts_v1.json.gz) | `9b97d20fe61a54d0c7c657c92a0c058641b4fe3ef31f7765bdfa9c0992398876` |
| [Separated gates](../../docs/content/benchlab/synthetic/separated_gates/artifacts/separated_gates_v1/matched_passage.json) | `3ceff33bafa4c9ebb8ed8666ac9b01e882c547444f638d415ab17524658d3486` |
| [1CRN](../../docs/content/benchlab/molecular/1crn/mouth_pilot.json) | `9c6de86b4d0a815f5905706656c58c6154fb3780b1294c8492f9c15726df807f` |
| [2LYZ](../../docs/content/benchlab/molecular/2lyz/mouth_pilot.json) | `c123760acfca531bebeb6339d913af0b0d0f8f9af6fc30f4226a1c3ed3066d78` |
| [2PK4](../../docs/content/benchlab/molecular/2pk4/mouth_pilot.json.gz) | `b3d5266210d59c7266b6c7294a4785c58008759317da1cfc5e38b1595973c828` |
| [Synthetic inventory](../evidence/static_synthetic_inventory_2026_12_31.json) | `64df784ab86f80b4b8b15dede3210a51e8f43118a57ac27fadc8d26c8342388a` |

The optional T-Ruxy arithmetic follow-up under [TopoMT #198](https://git.uibcdf.org/MolI/topomt/issues/198#issuecomment-23116) has a separately supplied binary, source archives and offline reproduction. The [receiving decision](truxy_owner_receiving_2026_12_31.md) permits an isolated BenchLab replay of the wide arithmetic. The scientific evidence above uses the SciPy/Qhull reference path.
