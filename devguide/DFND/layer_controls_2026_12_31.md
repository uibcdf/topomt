# Multiple interiors and packing in BenchLab

**31 December 2026** · [Read the six studies](../../docs/content/benchlab/synthetic/layer_comparison.md)
· [Static handoff](../topography_implementation_route.md#ten-milestones-for-the-static-handoff)

## What passed

All eight strict results agree with the independently checked partition
on region identity, exterior access and opening ownership. Across the
eight observations there are **53 wet regions and 41 physical openings**.
TopoMT reports 32 `Void`, 16 `Pocket`, 5 `Channel` and 41 `Mouth` records.
Counts across radii include different views of the same sites.

| Milestone | Acceptance evidence |
| --- | --- |
| 1. Extend the reference within fixed bounds | The largest input has 517 sites and 658 hull planes. The complete nearest-site proof checked 12,909 vertices and 19,854 edges counting copies by owner. |
| 2. Match multiple regions and openings | Every independent region has exactly one DFND owner and public parent. Each opening witness selects its own hull patch group. Missing, repeated or crossed openings fail the check. |
| 3. [Concentric walls](../../docs/content/benchlab/synthetic/onion_shells_3/index.md) | At 1.4 Å two covered surfaces separate the core, inner gap and outer gap. They contain 1, 4 and 3 enclosed regions. The core parent has 11 support atoms and the reference has 37 wall sites. |
| 4. [Five-arm cut](../../docs/content/benchlab/synthetic/pathological_star_void/index.md) | Four enclosed regions. The origin is blocked. The point (1, 1, 0) Å lies in `VOI-1`. |
| 5. [Septum](../../docs/content/benchlab/synthetic/two_chambers_septum/index.md) | Two enclosed regions. The 49 sites in the partition exclude the probe center across the entire separating section. |
| 6. [Porous block](../../docs/content/benchlab/synthetic/swiss_cheese_sparse/index.md) | Of 27 nominal centers, 22 share one nine-opening channel, one is enclosed and four lie outside the hull. A separate pocket contains none of those centers. |
| 7. [Dense packing](../../docs/content/benchlab/synthetic/packed_blob_dense/index.md) | A one-node void survives at 1.4 Å. Its capacity lies between 1.401859 and 1.401860 Å. At 1.402 Å all 1,005 tetrahedra are dry. |
| 8. [Loose packing](../../docs/content/benchlab/synthetic/pathological_packed_blob_loose/index.md) | From 1.4 to 2 Å the count falls from 31 regions to four. Two descendants of `CHA-1` have different access, `VOI-2` and `POC-2`. |
| 9. Verify projection and persistence | Match support, opening identity, cross-radius ancestry, wet and dry graphs and saved point queries. Eleven four-site enclosures pass an additional direct cage check. |
| 10. Receive the installed studies | Replayed all eight results and the public four-position example from isolated wheels. Checked both downloads for each study in the generated site. |

The [source inventory](static_projection_gates.md#benchlab-and-catalogue-inventory)
now matches **63 of 72 distinct profiles**. Nine remain. This is an
input coverage measure. It gives neither a probability of success on
proteins nor a completion percentage for the full delivery plan.

## What the checks establish

The [input reader and proof](../../devtools/benchlab/layer_reference.py)
bind each ordered PDB to the exact rational values of the numerical nm
model received at the strict query. The six inputs use argon of radius
1.88 Å. Work inside the convex hull of the centers. At the stated
probe radius the free set requires strictly positive clearance.
Partial position checks have a separate schema. They cannot establish
the number of regions and cannot substitute for a complete receipt.

We kept the general reference limits unchanged. A fixed study profile
admits 520 atoms, 680 triangular hull facets, 640,000 clipping steps
and 20,000 cell vertices. In the large triangular hulls SciPy proposes
faces. The reference checks their exact supporting planes, source
incidences and closure. The [cell proposal](../../devtools/benchlab/shell_proposal.py)
uses a common integer scale for equal-radius sites. Their common weights
cancel in every bisector. The [independent checker](../../devtools/reference_validator/verify/power_cells.py)
verifies the complete convex cells and reconstructs free vertices,
edges and incidence in the volume and on its boundary. At every radius
we require complete topology and resolved boundary ownership.

On each cell, squared distance to its site is convex. In the checked
free skeleton a greatest-clearance vertex supplies a witness for each
region and separately for each opening. The [receiver](../../devtools/benchlab/layer_replay.py)
locates those points through the public API and requires agreement
on all hull planes for each opening. At fixed sites, the larger probe's
free set is contained in the smaller probe's free set. A connected
descendant therefore has one earlier owner. Both the reference locator
and the public query check that owner at the same rational point.

The [additional geometric checks](../../devtools/benchlab/layer_positions.py)
cover each face of a proposed four-site enclosure using a disk bound.
For any point expressed as a convex combination of the corners, its
weighted mean squared distance to them is at most the squared radius
of their enclosing disk. At least one corner is that close. We also
require that the enclosed witness clears **all** atoms. The two closed
shell separators use the same face test. The septum uses a different
test. Convexity bounds the distance to the assigned site on each
rectangular tile by its four corner values.

The strict runs use SciPy/Qhull, the stock Rust clipper, one worker,
`shared_faces`, `min_size=0` and ordinary dry face adjacency. The checks
cover 2,951 wet node witnesses, 86 wet hull face witnesses and 8,687
dry tetrahedra in 105 components with 16,330 dry edges. A trusted
in-process pickle round trip preserves records, graphs and point
assignments. The [panel tests](../../devtools/tests/test_layer_panel.py)
pin the six receipt digests and check each owner and its mouths.
The same [equal-radius wall argument](shell_controls_2026_12_31.md#atoms-and-dry-support)
applies here. Public tetrahedral support and reference wall membership
answer different questions. This panel leaves detailed contact queries,
volume accuracy, nonuniform radii, subfeature extents and automatic
shape promotion open. Production DFND and its defaults are unchanged.

## Installed replay

On Ixtlilton in `MolI_dev@3.14`, use the
[clean single-hook build](depression_controls_2026_12_31.md#installed-replay)
at `cbd19b7c1d63d7aca186cd5b3f2d26ab4e7cf30f` with versioningit 2.3.0.
Both wheel installations used a temporary target and the existing
environment for dependencies. All 73 input PDBs and four demonstrations
matched the source bytes. Module and distribution versions in the
target agree with the VCS-derived version. The different versions
reported by the source checkout and the shared editable remain under
[#74](https://git.uibcdf.org/MolI/topomt/issues/74).

| Artifact | SHA-256 |
| --- | --- |
| TopoMT 0.5.0+1389.gcbd19b7c | `f48917c6b8f432774b2a4d781e289d2b9e0b4bac8a70a3234942a6b90370d3a9` |
| topomt-dfnd-rust 0.1.0 wheel | `d8bc717f4c585656f06aa3f6e8df00d8fc9a7859a56673fadd4a31b4cc6931a0` |
| Loaded stock extension | `dc1b57e0c4a2e306da4fe993569146166a03a50f06ec97cbeea313eb7e2124a8` |

Use absolute paths for the checkout `root`, empty scratch directory
`out` and isolated installation `target`. Start at the checkout root.
Keep assertions enabled and use one numerical thread. Repeat for the six
input names below, separately. The first three commands reconstruct
the proof and source observation. The last command replays the archived
observations using the installed code, data and extension.

```bash
case=onion_shells_3
python -m devtools.benchlab.layer_reference "$case" > "$out/ref.json"
python -m devtools.benchlab.layer_replay "$case" --backend rust --reference "$out/ref.json" --output "$out/result.json"
cmp "$out/result.json" "docs/content/benchlab/synthetic/$case/reference_v1.json"
(cd "$out" && PYTHONPATH="$target:$root" python -m devtools.benchlab.layer_replay "$case" --installed "$target" --backend rust)
```

| Source | Probe radii (Å) | Reference (s) | Reference peak (KiB) | Installed replay (s) | Replay peak (KiB) |
| --- | --- | ---: | ---: | ---: | ---: |
| `onion_shells_3` | 1.4 | 169.67 | 189,240 | 42.23 | 389,960 |
| `pathological_star_void` | 1.4 | 58.05 | 178,672 | 7.89 | 395,392 |
| `two_chambers_septum` | 1.4 | 26.30 | 164,212 | 6.40 | 350,676 |
| `swiss_cheese_sparse` | 1.4 | 35.16 | 163,048 | 14.74 | 347,432 |
| `packed_blob_dense` | 1.4, 1.402 | 28.14 | 156,816 | 5.04 | 344,244 |
| `pathological_packed_blob_loose` | 1.4, 2.0 | 16.92 | 150,296 | 9.97 | 319,388 |

These single-process observations on a shared machine include imports.
Reference time covers the independent construction and checking.
Replay includes all strict queries, checks and readback per row.
The runs used low priority and a 3 GiB address-space limit.

The two focused test groups passed 99 and 79 tests. Ruff lint and
format checks and targeted mypy passed on 16 files. The one-worker
Sphinx build with warnings as errors and notebook execution disabled
produced 681 HTML files. All 4,761 local link occurrences across eight
pages resolved, including anchors. All 12 downloads matched their
sources. The public example reproduced the four expected pairs with
the source and the installed wheels. Full-suite, notebook execution,
release packaging and other platforms retain separate qualification.
