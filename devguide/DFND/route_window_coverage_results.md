# Continuous confinement bounds on supplied routes

21 December 2026 · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180)
· [Frozen protocol](route_window_coverage_protocol.md)
· [BenchLab](../../docs/content/benchlab/synthetic/local_exits_and_walls.md#where-along-a-route-is-there-a-side-exit)

One probe diameter defines the full width of each moving window. For an
interval on a single leg, a smaller common slab can establish an exit
throughout that interval. A larger enclosing slab can rule out all lateral
exits throughout the interval. Both arguments use the independently
verified path along the leg. The side label is relative to the original
terminal facets. The retained outer evidence also distinguishes terminal
access from a slab without any escape to the original hull.

| Route | Window (Å) | Route (Å) | Laterally confined (Å) | Lateral escape (Å) | Unresolved (Å) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Narrow dense tube | 2.80 | 20.48927 | 20.48927 | 0 | 0 |
| Surface groove transect | 2.80 | 9 | 0 | 9 | 0 |
| Four-arm crossing, west to east | 1.875 | 15 | 12.18750 | 2.34375 | 0.46875 |
| Complete cubic lattice, 0.625 Å probe | 1.25 | 10 | 0 | 10 | 0 |
| Complete cubic lattice, 1.875 Å probe | 3.75 | 10 | 0 | 8.33333 | 1.66667 |
| Reserved rectangular lattice | 2.50 | 12.5 | 0 | 11.25 | 1.25 |

The tube has 18 intervals including six whose outer slab reaches a true
terminal and twelve with no original hull access. Four of its outer
slabs stay entirely inside the independent band of covered hull. The
remaining intervals use the full native clipped-piece check. The groove
has a checked upward path in each common inner slab. All seven intervals
retain the same original side opening. In the crossing, arclength from
the west tip gives confined intervals from 0 to 6.09375 Å and from
8.90625 to 15 Å. The center from 6.328125 to 8.671875 Å has lateral
access, with 0.234375 Å unresolved on either side. The independent
north-arm path verifies every retained slab that includes its turn.

The small-probe lattice reaches the side everywhere along the chosen lane,
even though both ends and the side share one original opening. The
1.875 Å lattice illustrates why a single closed slab does not establish
confinement of nearby centered windows. In the middle, the one-diameter
window centered at `x = 0` is tangent to the lateral coverage threshold.
An arbitrarily small shift either way brings a strictly free side point
into the window. The 0.83333 Å unresolved central span includes that
isolated negative. There are also two narrower unresolved spans near
the ends.

In the rectangular lattice a nonzero central band of station positions
has completely covered sides. For the nearest x row in this band, the
maximum squared distance to the nearest site on a lateral face is
`(|x_station| + 1/8)^2 + (1/4)^2 nm²`. The expanded radius is `9/32 nm`.
Equating the squared distances gives the half-width
`sqrt(17)/32 - 1/8 nm`, so this band is about 0.077 Å wide. It falls within
the 0.625 Å unresolved central span of the fixed refinement. The whole
route result preserves the independently proved center window and the
reference bound instead of extending either label across the remaining
uncertain interval. In both lattices the analytical coverage or path test
agrees on every measured slab.

## Replay and scope

```bash
python -m devtools.benchlab.route_window_coverage "$scratch/coverage-python.json.gz" --backend python
python -m devtools.benchlab.route_window_coverage "$scratch/coverage-rust.json.gz" --backend rust
cmp "$scratch/coverage-python.json.gz" "$scratch/coverage-rust.json.gz"
```

Both runs in `MolI_dev@3.14` on Ixtlilton used one CPU and one numerical
thread. Python took 21.65 s with 321,984 KiB peak RSS. Rust took 20.03 s
with 316,812 KiB peak RSS. The isolated clipping binary had SHA-256
`9b250c00b309b999c4c84cae6e409c9fcfd4875c00614ff8859fcc54676f1069`.
The [archive](../../docs/content/benchlab/synthetic/artifacts/local_exits_v1/route_window_coverage_v1.json.gz)
has SHA-256 `992049fbd58561047f9061e3fae734308857df1d0945bf0d12fbe2db03390b5a`
and was identical byte for byte. Both runs preserved the wet and dry
keys, original opening ownership and the public registration.
The focused route, section and report checks passed 34 tests. The earlier
fixed-window archive also reproduced byte for byte after the reader reuse.

The scoped result is a continuous bound for the original supplied route,
chosen normal on each leg and selected probe center. The archive contains
the positive or negative supporting slabs, original physical witnesses,
original terminal records, and exact arclength bounds. The adaptive
refinement stops at the declared depth. Finer transition bounds, body
reach in individual stretches, and transfer to the paired displaced
lattices remain separate. No public family or promotion rule is inferred
from these lengths.
