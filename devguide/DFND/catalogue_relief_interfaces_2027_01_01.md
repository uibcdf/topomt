# Close the synthetic catalogue with spikes and interfaces

**1 January 2027** · [Read the BenchLab comparison](../../docs/content/benchlab/synthetic/relief_and_interface_comparison.md)
· [Static acceptance checks](static_projection_gates.md)

## Scientific results

All **11 strict captures** matched the independently checked reference
region and opening ownership. The nine frozen systems have nine
habitable regions at the studied radii, with 36 physical openings.
`Topography` registers six pockets, two channels, one void and 36 mouths.
The observations include two fully excluded spike cuts at 4 Å.
All 72 distinct catalogue profiles now have a BenchLab study. One
historical PDB alias accounts for the difference from the 73 files.

### Tip geometry and the retained reference

The centered and off-center tips rise 10 Å above a planar triangle.
The exact decimal center-hull volumes are 20.398 and 16 Å³.
Each hull has one accessible region and three connected lateral patches
at 1.4 Å. The same tetrahedron is dry at 4 Å. We check these partitions
with both ordinary face and positive-area dry adjacency. Removing the
tip gives a retained hull of rank two. Directional discovery reports
`unsupported_geometry` and explicit evaluation of the tip is rejected
for an insufficient reference. The previous
[full-rank controls](relief_and_interface_admission.md#dry-relief-evidence)
qualify registration with a three-dimensional retained hull.

### Participant walls and dry bridges

| Frozen system | Dry banks | Wet parents and physical openings | Wall membership by participant |
| --- | ---: | --- | --- |
| Fused blocks | 1 | Fully excluded | No wet wall |
| Intermediate gap | 1 | Channel with 15 openings | 25 / 25 |
| Cropped slabs | 2 | Channel with 15 openings | 25 / 25 |
| Wide gap | 2 | Pocket with one connected opening | 25 / 25 |
| Three blocks | 3 | Two pockets, one opening each | 16 / 16 / 0 and 0 / 16 / 16 |
| Buried cavity | 1 | Void with no opening | 24 / 24 |
| Open cavity | 1 | Pocket with one opening | 26 / 26 |

In the 5 Å nominal gap the closest cross-participant pair is
5.8863 Å apart. Its expanded balls overlap at a 1.4 Å probe.
The exact check proves a sequence of five fully dry tetrahedra
from a pure left cell to a pure right cell. Adjacent cells share
a full triangular face. The cropped slabs preserve the opening
count and the identity of all 50 wall atoms and have two dry banks.
One slab bank still carries three cells supported by atoms from
both sides. The dry-bank count depends on the captured mesh and
the adjacency of the excluded carriers.

The wider blocks have a 7.148 Å gap between their x bands.
The plane halfway between these bands is entirely free inside
the center hull. Along that plane every center is at least half
the band gap away in x alone, while expanded atom radii are 3.28 Å.
Any tetrahedron spanning the gap crosses the free plane and has
wet support. Its exterior access remains one connected opening
across 28 hull face patches. Keep the registered one-mouth family
and the geometric extent of the exposure visible in the comparison.

The same dry bank supports the buried and open cavity examples.
The construction assigns two disjoint atom groups in each source.
The public declarations resolve those original atom indices and survive
trusted readback. In the two cavity examples the public atom contact
queries reproduce every independent wall atom. The buried void's
carrier support has 14 / 18 atoms. The open pocket's support has
24 / 20. The public contactable and wall lists match in these two
examples. Smaller-dimensional contact phenomena retain separate
controls. A declared association requires a further geometric result
before a spatial interface can be registered under
[#38](https://git.uibcdf.org/MolI/topomt/issues/38).

## Independent verification and scope

The [driver](../../devtools/benchlab/catalogue_relief_interfaces.py)
loads the frozen PDB, its ordered indices and the source profile hash.
It represents the decimal geometry and the exact received binary64 nm
values separately. Closest-pair distances, planar tip geometry and
participant bands can be verified from the decimal coordinates. The
whole-hull reference certifies the received model with the fixed
[bounded power-cell protocol](layer_controls_2026_12_31.md#what-the-checks-establish).
It requires complete topology and resolved hull incidence. The
strict query uses SciPy/Qhull, the stock Rust clipper, one worker,
`shared_faces`, `min_size=0` and ordinary dry face adjacency for
reproducing the principal records. The spikes also exercise
`positive_area` separately through relief discovery.

The receiver checks the free witnesses, per-region hull planes,
source support and matched registered parents and mouths. It verifies
9 wet parents, 1,099 local wet nodes and 128 hull-face witnesses.
The dry inventory reconstructs face incidence for 10,032 tetrahedra,
19,449 edges and 13 components across the 11 cuts. A local bridge
certificate clips each carrier using a subset of up to 16 original
atoms. A region-free proof with that subset suffices to establish the
dry cell. All five cells are independently certified in the
intermediate, buried and open bridges. The fused case uses the
stronger whole-hull obstruction proof. Its local subset certificates
cover two of the five path cells.

The whole-wall reference uses the equal-radius nearest-site region
ownership. Each owner with a strict free vertex can reach a physical
wall patch along the ray to its own site within its cell. The whole
certification and point matches supply evidence about the stated
probe and numerical model. Whole-shape discrimination, fine
relief on partially wet cells, molecular chemistry and conformational
transfer are distinct questions in the
[public delivery matrix](wet_feature_delivery.md#coverage-matrix).

## Reproduce from source

Use one numerical thread and one case per process. Set `out` to a
fresh directory and select any name from the BenchLab comparison.
Use the stock Rust companion and leave assertions enabled.

```bash
case=two_blocks_interface
python -m devtools.benchlab.catalogue_relief_interfaces "$case" --backend rust --output "$out/$case.json"
cmp "$out/$case.json" "docs/content/benchlab/synthetic/$case/reference_v1.json"
python -m devtools.benchlab.catalogue_relief_interfaces interface_pocket --backend rust --contacts
python -m devtools.benchlab.catalogue_relief_interfaces interface_pocket_open --backend rust --contacts
```

On Ixtlilton in `MolI_dev@3.14`, the six nontrivial interface
reference builds and replays ranged from 10.51 to 38.68 s. The
fully excluded fused block used 21.18 s. The two spike processes
used 3.36 and 3.33 s. Peak RSS across this panel stayed below
400 MiB. The separate contact measurements took 30.86 and
35.99 s including capture and imports. These timings describe
single runs on a shared machine.

## Installed replay

Build and install into separate scratch locations using the
[clean single-hook recipe](depression_controls_2026_12_31.md#installed-replay)
plus the stock companion. The test build used clean revision
`959f8c2c781b721f37024dd28260d98f8e57258c` and versioningit 2.3.0.
Module, distribution and VCS-derived versions agree in the installed
target. All 73 catalogue and four demonstration PDBs match the
source byte for byte.
The final builder edits clarify the three construction docstrings.
Comparing Python syntax trees with docstrings removed confirms that
the builder code matches the installed revision.

| Artifact | SHA-256 |
| --- | --- |
| TopoMT 0.5.0+1391.g959f8c2c | `1006a293a30bd0f8d698ae1bcd4c19a1e780a94c80eaa67c65667fc98b02cee7` |
| Stock Rust companion wheel 0.1.0 | `2ecec08084c8024ca480aef2ab6f6e4c7777de2fd3a272b1f65a4a9b34cc78f3` |
| Loaded stock extension | `dc1b57e0c4a2e306da4fe993569146166a03a50f06ec97cbeea313eb7e2124a8` |

Use absolute paths for the study checkout
`root`, isolated installation `target` and scratch `out`.

```bash
(cd "$out" && PYTHONPATH="$target:$root" python -m devtools.benchlab.catalogue_relief_interfaces "$case" --installed "$target" --backend rust)
```

Repeat with `--contacts` for the two interface cavity cases. The
receiver checks that the TopoMT module, the imported native extension
and the original PDB are all inside the temporary installed target.

| Case | Installed elapsed (s) | Peak RSS (KiB) |
| --- | ---: | ---: |
| Centered spike | 3.51 | 288,224 |
| Off-center spike | 3.45 | 288,508 |
| Fused blocks | 7.87 | 335,812 |
| Intermediate gap | 9.33 | 359,896 |
| Cropped slabs | 5.97 | 316,072 |
| Wide gap | 7.11 | 358,752 |
| Three blocks | 7.11 | 342,068 |
| Buried cavity with contacts | 33.92 | 407,664 |
| Open cavity with contacts | 38.16 | 406,416 |

All eleven strict results and both detailed contact records matched
their frozen receipts. The two directed test groups passed 102 and
79 tests. Ruff, format and focused mypy passed. The public example
recovered the buried void and the open pocket from both source and
wheel. The off-center spike also matched its receipt with the Python
backend. A one-worker Sphinx build with warnings as errors produced
691 HTML pages with notebook execution disabled. The eleven affected
pages had 6,572 resolving local link occurrences and 20 downloads
matching the source bytes. Full-suite, notebook execution, public
release and other-platform qualification remain separate gates.
