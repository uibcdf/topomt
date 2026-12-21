# Select a displaced separator within a parallel family

**20 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) and [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The [BenchLab transfer](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/displaced_separator.md)
uses the [nonmonotone overhang](overhang_pass.md) with a local
column displacement and a shorter open interval on the north side.
The detector receives two anchor positions and a height range.
The reference plane and event heights enter only scoring.

## Selection and verification

Use three sources for candidate offsets within the x interval of
the lateral anchors. Start from their midpoint, positive-area
wall atoms intersecting the height window and patch witnesses of
the finite minimum-hop route. Deduplicate exact coordinates
while retaining their sources. Sweep the complete event schedule
on each proposed plane. A qualifying closure begins and ends
between open bands. At each event-band witness require agreement
with strict horizontal connectivity. Verify that explicit paths
through the candidate gaps reach both sides. A blocked line
certifies separation within that slice. A clear line needs the
lateral path evidence.

Order verified closures by their height interval widths. Use the
greatest proved lower width as the cutoff and retain every candidate
whose upper width could match it. Keep all evaluated rejections.
These bounds rank the candidates in the proposed family.

## Measured contrasts

On the displaced case the midpoint, one other wall coordinate and
two DFN crossing coordinates lack the required reclosure. The one
verified candidate comes from positive-area wall atoms at
`3/32 nm`. The reference uses that same plane and a separate circle
quadratic for each transition. It checks the five registered slabs
with independent power cells. At the registered closed height the
slab has two regions and two openings. The cap below has one region
with two openings.

The northern opening is 0.29485231009 nm. The last gap closes at
0.29644296107 nm and the southern gap opens at 0.30745058781 nm.
Lowering the overhang shortens the first northern open interval by
about `0.00050681 nm` relative to the centered case. The measured
closure spans about `0.01100763 nm`. The centered control selects
`x=0` and the detached banks abstain while retaining a finite
four-crossing route. The detached control has its own independent
wall-separation certificate.

This study validates recovery of a plane offset and the event order
within a declared orientation. The [oblique transfer](oblique_separator.md)
searches over orientations of vertical planes from native wall atoms.
Selection on more general separating surfaces remains open.

## Replay

```bash
python -m devtools.benchlab.displaced_separator reference "$scratch/displaced_separator_reference_v1.json.gz"
python -m devtools.benchlab.displaced_separator observe "$scratch/python.json.gz" --backend python
python -m devtools.benchlab.displaced_separator observe "$scratch/rust.json.gz" --backend rust
cmp "$scratch/python.json.gz" "$scratch/rust.json.gz"
```

The paired trials took 10.91 s and 161,236 KiB peak RSS in
`MolI_dev@3.14` under the registered resource bounds. Both used
SciPy 1.18.1 for triangulation. The Rust clipping companion from
TopoMT `05cf1026fc7ae771b9e1853ac47a8e0c0be911b6` built with `rustc`
1.100.0 had SHA-256
`98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2`.
Both observations were byte-identical with SHA-256
`659e9740330331b2e7fb89b8ece462258ff2e90d9209d1852b0916b71cc9783d`.
