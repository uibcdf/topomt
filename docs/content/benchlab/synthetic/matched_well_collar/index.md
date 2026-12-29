# A well with a narrowed mouth

The two wells have identical centers, a complete floor, and one
vacant axial column opening at the top. Four atoms around that
opening have larger radii in the collared well. The starting probe
fits in both wells. As its radius grows, we follow the center at
the lowest vacant site and a second center halfway toward the
next vacancy.

The [frozen construction and checks](protocol.md) give exact
contact radii for the axis. A strictly free axial line reaches
the top until the expanded cardinal atoms cover the top plane.
At that radius the entire hull boundary is covered. The center
can still fit away from the planes where the atoms are sampled.

| Fixed center | Fit limit (Å) | First closed radius, uniform well (Å) | First closed radius, collared well (Å) |
| --- | ---: | ---: | ---: |
| Lower axial center | 1.25000 | 1.25000 | 1.09375 |
| Interlayer center | 1.54508 | 1.25000 | 1.09375 |

In the collared well the lower center stays free after closure.
In the uniform well that center touches atoms at closure, while
the interlayer center is still free and enclosed. Thus a position
that loses fit can sit near a surviving trapped region.
This includes an open-roof lattice without a separate collar.
The fit and escape limits are local to each center and the
stated all-atom model.

## What Topography reports

With the smallest probe, each model has one `Pocket` and one
`Mouth`. The mouth areas already differ, at 0.41165 Å² for
the uniform well and 0.09994 Å² for the collared well.
At the same probe of 1.171875 Å, the public parents describe
different kinds of accessible space.

| Well | Parent at 1.171875 Å | Physical openings | Opening area (Å²) | Center volume (Å³) |
| --- | --- | ---: | ---: | ---: |
| Uniform | `Pocket` | 1 | 0.02468 | 0.98466 |
| Collared | `Void` | 0 | 0 | 0.73933 |

The center-volume measurements agree with the independent
all-atom bounds. At 1.328125 Å the lower position overlaps atoms
in both wells, but the interlayer position belongs to one of
two checked voids. At 1.5625 Å both entire hulls are dry.
The exact reference, Python and Rust agree on the checked
component and opening partitions. Identical feature IDs at
different radii refer to their respective captures.

The uniform well illustrates why the absence of trapping at one
position is insufficient evidence for naming the whole feature.
Compare independently verified positions, openings and volumes
at the probe scales relevant to the intended interpretation.
The [volume partition](volume_partition.md) follows the extent of
the original Pocket and distinguishes closure from loss of fit
through the later split into voids.
The [point and descendant comparison](anchor_ownership.md) follows
both voids through an exchange of display IDs. It shows how the
upper void survives after its midpoint no longer fits.

## Replay the matched wells

The driver constructs each registered geometry, checks topology
against the independent all-atom reference, and reads physical
openings and probe-center volumes through `Topography`. With the
standalone Rust library it also compares both native implementations.

```sh
python -m devtools.benchlab.well_collar uniform uniform.json.gz --rust-library "$dfn_clip"
python -m devtools.benchlab.well_collar collar collar.json.gz --rust-library "$dfn_clip"
```

{download}`Uniform well <uniform_v1.json.gz>` ·
{download}`Collared well <collar_v1.json.gz>`

[TopoMT #178](https://git.uibcdf.org/MolI/topomt/issues/178)

```{toctree}
:hidden:

protocol
volume_partition
anchor_ownership
```
