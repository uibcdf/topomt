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
