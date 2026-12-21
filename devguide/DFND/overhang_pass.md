# Resolve nonmonotone section connectivity under an overhang

**20 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) and [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The [BenchLab transfer](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/overhang.md)
places one expanded sphere above the northern route of the
[raised wall](raised_wall_pass.md). Each section can split, join
or become blocked as the height changes.

## Event bracket and complete gap inventory

For the declared middle plane, project every intersecting sphere
to its circle. Use squared-distance bounds to discard circles
that cannot meet the vertical window. Only atoms 5, 6, 7 and 17
remain active. At each height their intersections with the middle
line are closed intervals. The order of interval endpoints and
their coverage of the footprint can change only at a circle
extremum, a circle-circle intersection or a footprint edge contact.
Enclose those heights with rational intervals and group overlapping
enclosures. Check one rational witness in each intervening band.
This identifies the full gap count throughout each open band.

The order is `0, 1, 2, 1, 0, 1, 2`. Atom 17 first splits the
northern gap at its lower extremum. Its contacts with atoms 7
and 6 are only about $4.218\times10^{-6}$ nm apart in height.
The southern gap opens above the closure, then atom 17 separates
from atom 7 and the northern gap reopens. The inferred gaps give
the same open and closed states as the strict native horizontal
partitions. For each open gap verify the entire path between the
two basin witnesses and preserve its ordered DFN trace.

In this fixture the transverse chord to $x=\pm0.25$ nm from a
free point on the separator can always move away from every
middle-plane atom. The side-row sites that can obstruct the chord
have duplicates in the middle plane with the same $y$, height
and radius. Clearance from that middle site bounds clearance from
the corresponding side site. The remaining outer sites are too
far from the chord over the registered height window. At the two
ends of the chord the active northern and southern intervals reach
the footprint edges. Their complement is one interval containing
both the gap coordinate and the witness with $y=0$. Therefore this
design yields lateral continuity whenever a middle gap exists.
The exact all-atom path checks exercise the argument in each band.

## Verify distinct domains

The five separately checked power-cell slabs give the ordered
states separate, connected, separate, connected, connected. At
the registered closure height 0.3046875 nm the slab has two
regions and two boundary openings. The full cap below that height
still has one region and two openings because the earlier route
remains in the interior. The complete center hull has one region
and one opening. Its native graph connects the two witnesses at
the closure height by four crossings.

This transfer resolves the nonmonotone state sequence on a supplied
separator. The [displaced follow-up](displaced_separator.md) recovers
its position from the DFND within a declared orientation.

## Replay

```bash
python -m devtools.benchlab.overhang_pass reference "$scratch/overhang_reference_v1.json.gz"
python -m devtools.benchlab.overhang_pass observe "$scratch/python.json.gz" --backend python
python -m devtools.benchlab.overhang_pass observe "$scratch/rust.json.gz" --backend rust
cmp "$scratch/python.json.gz" "$scratch/rust.json.gz"
```

The paired native observations took 8.12 s and 162,624 KiB peak
RSS in `MolI_dev@3.14` under the registered serial limits. The
mesh came from SciPy 1.18.1. The isolated Rust clipping companion
built from TopoMT `74bd620b4f03162fa6e7533b1e901ed3c1cfc477`
with `rustc` 1.100.0 had SHA-256
`98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2`.
Both observation files were byte-identical with SHA-256
`42bea6d44cbd687cfe035c96965ac966deaa6ca15b482710641072a2762c8a34`.
