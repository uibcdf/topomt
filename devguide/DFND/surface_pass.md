# Validate wall passes against a finite-volume bypass

**20 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) and [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The [BenchLab case](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/index.md)
exercises the [surface acceptance](feature_and_motif_development_plan.md#depth-merge-tree-at-a-fixed-radius)
at one fixed radius with a designated wall and a rival interior route.

## Independent expectations and observed supports

The atomic model and protocol were fixed before the native query.
The nearest floor center gives the upper wall height in each vertical
column. At the two basin centers the height is three quarters of a
lattice spacing. The separating plane crosses a ridge of three
expanded balls with two tied minimum wall heights at $\sqrt{21}/4$
spacings. Three-dimensional ball inequalities and the plane-crossing
bound give the absent/present tests at the two virtual caps. The
exact segment checker accepts both lifted wall paths and the bypass.
Every unit square retains at least three floor corners, so the
distance to the nearest floor site is at most one spacing.
Consequently the wall height is Lipschitz with constant at most
4/3. With sampling at 1/32 spacing, linear interpolation of the
lifted stations stays within 0.057 Å vertically above the wall.
This conservative bound includes the upward rounding of the heights.
The full-hull independent power-cell check also confirms the single
finite region and exterior opening. The virtual caps are used for
internal sections, with no change of atom, probe or native mesh.

In the recorded mesh, the bottom-up groups of the basin centers
first join at zero hops from the hull opening. The join connects
two higher groups through a plateau of eight regions. The three
crossings of $x=0$ all belong to that same plateau. Each checked
route uses five native crossings. Breaking minimum-hop ties by
region ID follows the northern pass on this mesh. Its
source patches are `[11, 12, 19, 20, 23]` in trace order, compared
with `[10, 15, 16, 21, 22]` for the southern pass and
`[11, 24, 26, 28, 22]` for the bypass. The two low apertures
are separately resolved in the capped section. The associated
limiting wall atom pairs are `(6, 7)` and `(5, 6)` in source order.
The basin witness supports include atoms 1 and 11. The bounds
kept per source atom and region measure positive spherical area
on the full carrier. The cap apertures have their own planar areas.

This test locates two known surface passes even when the topological
join also admits a competing interior route. A future selector needs
the continuity of the wall within a declared geometric support. It
should keep equal passes and compare a withheld geometry with only
one relevant pass or with two regions joined exclusively in the
interior. The present measurement starts from supplied basin positions,
the separating plane and the declared wall. Public registration of
surface motifs remains a separate delivery.

## Replay

```bash
python -m devtools.benchlab.surface_pass reference "$scratch/reference_v1.json.gz"
python -m devtools.benchlab.surface_pass observe "$scratch/python.json.gz" --backend python
python -m devtools.benchlab.surface_pass observe "$scratch/rust.json.gz" --backend rust
cmp "$scratch/python.json.gz" "$scratch/rust.json.gz"
```

The independent replay was 3.14 s and 153,724 KiB peak RSS.
The serial Python and Rust observations together were 15.19 s
and 174,792 KiB peak RSS under the protocol bounds on Ixtlilton.
Both stages ran in `MolI_dev@3.14` with SciPy 1.18.1 and Python 3.14.10.
The Rust companion was compiled offline with one worker from
`f0c227185ef54b0b2778e38d9d59930bde97ea35` with `rustc` 1.100.0.
Its SHA-256 was `98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2`.
The two observation files are byte-identical and share digest
`e5c91b03ff10757797523872e1e0efc1d2c47d5ffe59e9c8f6d60da9b7522452`.
