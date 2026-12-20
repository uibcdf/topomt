# Free volume between two nearby junctions

**20 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) · [Wet geometry, step 4](wet_feature_delivery.md#4-localize-structures-within-a-component)**

The [paired forks](../../docs/content/benchlab/synthetic/paired_channel_junctions/index.md)
and the [four-arm crossing](../../docs/content/benchlab/synthetic/four_arm_crossing/index.md)
retain their original inputs, power-cell references and graph cuts.
The [follow-up protocol](../../docs/content/benchlab/synthetic/paired_channel_junctions/corridor_protocol.md)
fixes the junction voxels and, in the paired case, the central
connector voxel before measuring volumes. The strict inputs use
SciPy/Qhull, with both Python and Rust clipping.

## Physical sections

The independently checked full-hull topology is unchanged in both
systems. At x = ±1.25 Å each sampled section has one free piece
with no hull openings and area 2.4015–2.4413 Å².
At x = 0 the paired fork's section is still internal, with area
0.4072–0.4180 Å². In the crossing the plane meets the two original
north and south mouths in one free piece of area 8.7255–8.8049 Å².
The matched sections expose the spatial difference independently of
graph volume assignment.

## Where the same graph topology gives different extents

The free reference connector volume is 2.289805 Å³. Widths 2 and 3
preserve a connector with 1.944432 Å³ in the reference voxel and
0.345372 Å³ outside. The remaining 0.345372 Å³ of the voxel is
assigned to junctions. The descending thinning order retains this
split. Ascending thinning recovers the full voxel and includes
2.701677 Å³ outside it. Each order places eight regions in the two
junction bands. Their region memberships differ.
The pooled junction error agrees to the displayed precision
(3.147393 Å³ missed, 0.935773 Å³ excess), but it does not resolve
the connector tradeoff.

At widths 4 and 5 a single merged band contains 2.217606 Å³ of
the reference connector. Another 0.072198 Å³ is assigned elsewhere.
The predicted cut no longer has a residual passage between two
junctions. The true crossing has a degree-four band across the
valid widths and no connector voxel. Its thinned cut misses
0.803473 Å³ of the reference junction and adds 3.365712 Å³ outside,
while its mean witness coincides with the construction point.

Keep the alternative cuts. Selecting a cut from the number of
openings, the mean witness or pooled junction error alone can
discard its spatial treatment of the connector. Evaluate
junction volume and corridor ownership independently before using
a rule to assign motifs on more general geometries.

## Replay

Use the [runner](../../devtools/benchlab/junction_corridor.py) with
a private scratch directory. Run each stage on a single CPU.

```bash
python -m devtools.benchlab.junction_corridor paired_channel_junctions reference "$scratch"
python -m devtools.benchlab.junction_corridor paired_channel_junctions prediction "$scratch" --backend python
python -m devtools.benchlab.junction_corridor paired_channel_junctions score "$scratch" --backend python
```

Repeat for `four_arm_crossing` and run prediction and scoring again
with the Rust companion and `--backend rust`. Both backends reproduce
the strict graph signatures and all volume intervals. The two
reference stages with the small fixture test took 30.05 s elapsed
and 175940 KiB peak RSS. The two prediction and scoring pairs took
13.41 s for Python and 12.43 s for Rust on Ixtlilton, using
`MolI_dev@3.14`, one CPU and the same caps as the protocol.

The compressed [observations](../../docs/content/benchlab/synthetic/paired_channel_junctions/corridor_observations_v1.json.gz)
have SHA-256 `9e492e5a6ee1d084f80b5f29f277c6a797758222b125af4bd0fa550dcb557cdf`.
The 32 targeted tests passed in 26.97 s elapsed, with 339800 KiB peak
RSS. They cover both backends, the historical graph cuts, the
unequal-arm and narrowed-arm controls, documentation and reporting.
