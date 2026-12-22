# Capacity cores and depth plateaus in the two-chamber tube

**20 December 2026 · [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)**

The [BenchLab result](../../docs/content/benchlab/synthetic/two_chamber_tube/core_fields.md)
tests the capacity and depth predictions in step 4 of the
[wet feature plan](wet_feature_delivery.md#4-localize-structures-within-a-component).
The five-node tube gives two capacity births and one hop-depth
birth at the throat in either node order. Its physical counterpart
has a known clearance field and two meshes of the same free space.

## Reference and measurement

On each half-axis, solve the equality of the middle and end ring
clearances by rational bisection with squared-distance comparisons.
At fixed axial position, moving toward the axis increases clearance
from the nearest original ball of each ring. The two solutions are
at approximately ±3.237621055 Å with capacity 3.088468444 Å.
The terminal opening limit is 2.803300859 Å and the interior join
limit is 2.178300859 Å. The independent power-cell reference
enumerates the free regions and openings at all six sampled radii.

The four declared additions are strictly inside the original hull.
For each new ball, the center is 1.875 Å from the center of its
parent and the radius is 0.625 Å, giving 2.5 Å against the parent
radius of 3.125 Å. A common probe dilation preserves containment.
This establishes invariance of free space across the meshes for
every probe radius before comparing DFND.

Save the native radius tree and the fixed-radius bottom-up
prediction before using either analytic peak as a witness. At
2.15 Å, use every physical opening as a source with depth zero in
its incident regions. Compare exact volume enclosures of the union
of maximal hop-depth regions and the full finite parent. In the
original mesh the deepest plateau contains four regions at two
crossings and has volume 1.531053530 Å³. In the changed mesh one
region reaches three crossings and has volume 0.008531041 Å³.
Both contain every incident region of the middle axial witness.
The full volume enclosures overlap and round to 15.847631579 Å³.
The two enclosed parents at 2.85 Å have
undefined mouth depth. The physical join occurs in the same radius
bracket on both meshes, 2.15 to 2.20 Å.

The depth plateau has a mesh-specific extent. Reserve a spatial
extent for a chamber or throat supported by explicit geometry.
This control addresses localization evidence for the two core
fields. A surface saddle still requires a wall-continuity control
with a competing interior shortcut.

## Replay

The [protocol](../../docs/content/benchlab/synthetic/two_chamber_tube/core_fields_protocol.md)
and [input](../../docs/content/benchlab/synthetic/two_chamber_tube/core_field_input_v1.json)
are pinned in the [runner](../../devtools/benchlab/tube_core_fields.py).
Run stages serially in the development environment under the
resource bounds in the protocol. For the Rust runs, install the
same source revision of the native DFND clipping companion.

```bash
python -m devtools.benchlab.tube_core_fields reference "$scratch"
for mesh in original buried; do
    for backend in python rust; do
        python -m devtools.benchlab.tube_core_fields prediction "$scratch" --case "$mesh" --backend "$backend"
        python -m devtools.benchlab.tube_core_fields score "$scratch" --case "$mesh" --backend "$backend"
    done
done
```

Python and Rust clipping reproduced the same recorded predictions
and scores on each SciPy/Qhull mesh. The run used Python 3.14.10,
NumPy 2.5.5 and SciPy 1.18.1. The [DFND Rust companion](../../devtools/benchlab/rust_clipping/Cargo.toml)
was built from `d5a18d34b926de33f527ea6c8ba8299c8c9ad7e2`
with `rustc` 1.100.0. Its binary SHA-256 was
`277930f7bfd12d4255ca863c30c0a73b752702615ed99e9d45ec64631c075c83`.
The eight native stages used
24.35 seconds in total and at most 169,252 KiB RSS on one CPU on
Ixtlilton. The independent reference is a separate stage. The
[frozen record](../../docs/content/benchlab/synthetic/two_chamber_tube/core_fields_observations_v1.json.gz)
has SHA-256 `c9679f1bdb5f5b5545bc4b22afd486825339a86506e265ccca580173e39b29b6`.

## Registered depth motifs

The [public query](../../docs/content/user/reading_topography.md#find-depth-cores-and-saddles)
returns the depth tree's local maxima and joins from the wet parent's
feature ID. Each pass at a join keeps every crossing to the deeper
groups, including the face and seam IDs. A cut groups the original
wet regions at or above the chosen depth. The
[blind-arm control](../../tests/test_feature_depth_motifs.py) confirms
that the join at seven crossings retains two tied passes leading to
the same pair of deeper cores.

Replay the two physical mesh controls in `MolI_dev@3.14` with
`python -m devtools.benchlab.tube_core_fields public-depth "$scratch" --case original`.
Use the same route with `--case buried` and repeat with `--backend rust`.
Each backend reproduced the original depth fields, axial witness
incidence, both openings and absence of a depth tree for the enclosed
lobes. The runs took about five seconds per backend and at most 166 MiB
peak RSS on one CPU. The
[public receipts](../../docs/content/benchlab/synthetic/two_chamber_tube/public_depth_motifs_v1.json.gz)
have SHA-256 `aa6ccc607c18834e129026eafb7ab2e4bd9588280042d4b0818b46c93c9fa951`.

The focused regression run passed 50 tests, including the public guide
example, the original depth profile, bottom-up analysis and the channel
motif controls. The production type checks and Sphinx HTML build passed.

A Linux/Python 3.14 development wheel from source commit
`94fb0e2ccafe078fa82a23ed65bb7e357c41eeaf` ran the public pocket
example from an isolated install. The wheel metadata and generated
version agreed, and the motif implementation matched the committed
sources (SHA-256 `20c1f396832615deef4e1295a2168ff901420f028c2eebc5a5f8d30e95753238`).

## Registered capacity motifs and interior joins

The [public query](../../docs/content/user/reading_topography.md#follow-capacity-cores-as-the-probe-radius-changes)
retains the branches inside one captured parent. Every larger
region belongs wholly to one smaller region because the strict
free sets are nested. Locate one of its free witnesses to establish
the receiving owner, working upward from the captured cut to fix
scope. Keep physical openings in a separate lineage. Report the
first gain of exterior access for a previously enclosed branch.

On descending through the sampled cuts, first appearances define
the observed cores. A later join has a smaller passing radius and
a larger failing radius. Compute conservative prominence bounds by
subtracting the join bracket from the capacity bracket. A core
already present at the largest radius has a one-sided capacity
bound. A sweep ending before a join reports its observed extent
through the captured radius. Representative routes verify the
receiving finite connection. Exact limiting paths and additional
events between cuts require further localization.

Both meshes recover two lobes in (3.08, 3.09] Å, two gains of
exterior access in (2.78, 2.85] Å and one interior join in
(2.15, 2.20] Å. Each prominence is bounded within 0.88 to 0.94 Å
to the displayed precision. The three-crossing and zero-crossing
join witnesses both recover the same event. The reprobes reuse each
mesh and preserve its wet, dry and public capture.

Run `python -m devtools.benchlab.tube_core_fields public-capacity "$scratch" --case original`
and repeat with `--case buried` and with `--backend rust`. All
four replays took about 11 seconds combined on one CPU, with
peak RSS below 167 MiB. Python and Rust produced identical
[replay receipts](../../docs/content/benchlab/synthetic/two_chamber_tube/public_capacity_motifs_v1.json.gz)
with SHA-256 `918e2279edcb8715ab03d9b1d90e81ea8f40b60c2a3f9122e98cc0e134f650d5`.

The [axial capacity certificate](public_axial_capacity.md) now localizes
both peaks and the throat on these two meshes, records the native pass
and fail at adjacent binary64 radii and verifies a second route with
the same limiting capacity. The sampled query remains available for a
general parent and an explicit radius sequence.

The focused run passed 54 tests. It included the public reader example,
the earlier radius-tree replay, a captured lobe whose join lies below
its sweep, unresolved membership, depth motifs and the channel controls.
The source type checks and Sphinx HTML build passed.

An isolated Linux/Python 3.14 wheel from source commit
`6a7518767488c73d5be2f866949e6fd31a7b2a92` ran the public capacity
example using the installed TopoMT package. The generated version and
wheel metadata agreed, and the runtime implementation matched the
committed sources (wheel SHA-256
`b4e7669f45149f0a074cb79752120e8389c86181fd10a257c18f19af129ea39e`).
