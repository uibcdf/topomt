# The same through-line in the regular and displaced lattices

21 December 2026 · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180)
· [Frozen protocol](paired_lattice_route_coverage_protocol.md), commit `b1eb1d6a`
· [BenchLab](../../docs/content/benchlab/synthetic/pathological_jittered_cube/lattice_exposure.md#follow-the-same-route-across-both-lattices)

Both exact input models admit the entire line `y = z = -11/40 nm`
between the negative and positive x sides of their original hulls. The
displaced endpoints lie at approximately −8.152 and +6.117 Å versus
−8 and +6 Å in the regular lattice. Assign the actual supporting facet
at each checked endpoint its terminal role. Track physical openings by
their original patch IDs. An opening can span a terminal and a lateral
facet, including the shared positive-side opening in these two captures.

| Lattice at a 0.4 Å probe | Through-route (Å) | Confined entrance (Å) | Lateral escape after the entrance (Å) | Unresolved transition (Å) | Public registry |
| --- | ---: | ---: | ---: | ---: | --- |
| Regular | 14.000 | 1.000 | 12.900 | 0.100 | 1 Percolating |
| Displaced | 14.270 | 1.090 | 13.081 | 0.099 | 1 Channel and 49 Mouths |

Both captures match all 49 original physical openings and their single wet
owner. From each negative end the probe starts laterally confined at the
0.8 Å window scale. The supported transition intervals, measured from
the respective entrances, overlap from about 1.090 to 1.100 Å. Both long
following stretches admit lateral escape. The native inner pieces retain
an original lateral witness for all 33 positive intervals in each case.
The independent direct transverse rays corroborate 31 of those intervals
in the regular lattice and 32 in the displaced lattice. The remaining
intervals have connected-slab evidence. A direction with no direct exit
can coexist with escape within the same window.

The measured entry confinement and long lateral stretches are common to
the two routes despite their different registered families. Any update
to the public promotion rule needs a defined spatial scope and additional
evidence covering the claimed whole feature. Probe-body reach and atom
contacts by stretch remain separate measurements.

```bash
python -m devtools.benchlab.paired_lattice_route_coverage "$scratch/paired-python.json.gz" --backend python
python -m devtools.benchlab.paired_lattice_route_coverage "$scratch/paired-rust.json.gz" --backend rust
cmp "$scratch/paired-python.json.gz" "$scratch/paired-rust.json.gz"
```

On Ixtlilton, both sequential runs used one CPU and one numerical thread
in `MolI_dev@3.14`. The Python run took 32.93 s and 336,488 KiB peak RSS.
The Rust run took 30.74 s and 324,544 KiB peak RSS. The isolated Rust
clipping binary had SHA-256
`9b250c00b309b999c4c84cae6e409c9fcfd4875c00614ff8859fcc54676f1069`.
Both runs produced the same [archive](../../docs/content/benchlab/synthetic/artifacts/local_exits_v1/paired_lattice_route_coverage_v1.json.gz),
SHA-256 `b77d79d508983c30203c62c87d275b78fd9b87f407eb519a82683cc86c47d67e`.
