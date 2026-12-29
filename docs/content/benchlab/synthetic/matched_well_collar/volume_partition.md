# Where does the original pocket volume go?

The [matched wells](index.md) show that one center can lose fit
while a second center remains trapped. Here the starting
`Pocket` supplies the entire initial free-center support.
We follow that support through [five registered probe radii](volume_partition_protocol.md)
and account for its volume in three parts. Open centers still
fit and reach the hull boundary. Enclosed centers still fit
and have no exit. The remainder has lost fit.

## How the volume follows the original feature

The centers, atomic radii and hull stay fixed. The larger
probe's free space is a subset of the smaller probe's free
space. Each later connected component fits wholly inside
one earlier component. DFND uses a free witness to trace
that membership, and the independent checker locates the
same witnesses in the starting capture.

Each cut uses the public `Topography.get_center_volume_balance()`
and retains the matched feature IDs, physical openings and
component volumes. Sum only the selected parent's descendants.
The percentages use the original parent volume as denominator.
They describe changing probe-center support in a fixed atomic
model. The transitions are sampled in probe radius.

## Fractions of the two starting pockets

The starting center volumes are **4.72401 Å³** for the
uniform well and **3.94988 Å³** for the collared well. The
fractions below use each well's own starting Pocket.

| Well | Probe (Å) | Open (%) | Enclosed (%) | Lost fit (%) |
| --- | ---: | ---: | ---: | ---: |
| Uniform | 0.937500 | 100 | 0 | 0 |
| Uniform | 1.171875 | 20.8437 | 0 | 79.1563 |
| Uniform | 1.328125 | 0 | 3.5564 | 96.4436 |
| Uniform | 1.484375 | 0 | 0.0722 | 99.9278 |
| Uniform | 1.562500 | 0 | 0 | 100 |
| Collared | 0.937500 | 100 | 0 | 0 |
| Collared | 1.171875 | 0 | 18.7177 | 81.2823 |
| Collared | 1.328125 | 0 | 2.7264 | 97.2736 |
| Collared | 1.484375 | 0 | 0.0432 | 99.9568 |
| Collared | 1.562500 | 0 | 0 | 100 |

At 1.171875 Å all the fitting center volume in the collared
well is enclosed. That volume is **18.72% of the starting
Pocket**. The first percentage concerns the space that still
fits the larger probe. The second uses the original support.
At 1.328125 Å both wells retain two enclosed descendants,
but the great majority of the original volume has lost fit.

At the exact closure radius the hull becomes covered. Every
center free at a later sampled radius remains free for smaller
probes back to closure. This gives an independent continuous
lower bound of 0.7393 Å³ enclosed in the collared well from
1.09375 to 1.171875 Å, and 0.1680 Å³ in the uniform well from
1.25 to 1.328125 Å.

## Follow just the upper void

Select the upper Void at 1.328125 Å. In the uniform well,
0.00170654 Å³ of that selection remains enclosed at 1.484375 Å.
In the collared well it is entirely excluded, even though the
lower void still contributes 0.00170654 Å³ to the original
Pocket. The earlier upper void and the later lower survivor in
the collared well both display `VOI-1` in their own captures.
The reprobe inclusion witnesses recover their distinct ancestry.

An [additional probe at 1.40625 Å](anchor_ownership.md) resolves
the intermediate step. Both voids still exist, but the collared
upper void has lost its midpoint and changed its display ID.

## Reproduce the volume partition

```sh
python -m devtools.benchlab.well_volume_partition uniform uniform.json.gz --rust-library "$dfn_clip"
python -m devtools.benchlab.well_volume_partition collar collar.json.gz --rust-library "$dfn_clip"
```

{download}`Uniform well volumes and ancestry <uniform_volume_partition_v1.json.gz>` ·
{download}`Collared well volumes and ancestry <collar_volume_partition_v1.json.gz>`

[TopoMT #178](https://git.uibcdf.org/MolI/topomt/issues/178)

```{toctree}
:hidden:

volume_partition_protocol
```
