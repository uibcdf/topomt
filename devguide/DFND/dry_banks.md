# Dry components and physical exclusion on the lattices

**15 December 2026, under [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The [primary protocol](../../docs/content/benchlab/synthetic/pathological_jittered_cube/dry_protocol.md)
in `6e755ab` separates the original exploratory observations from the
checks of dimensions, coverage, source correspondence and nesting.

## Additional control after measuring the dry fraction

The first integration found 0.056119 Å³ of fully dry tetrahedra within
955.94 Å³ excluded from the displaced small-probe hull. This motivated
a second control. Keep the original four cases, probes and mesh rules.
Test the hypothesis that the **physical excluded set** stays connected
in each case, even when the dry graph has zero or several components.
Check that the displaced small-probe dry supports come from straight
lines of nominal sites. Measure the whole excluded set's principal
spreads to compare with those of the dry tetrahedra.

In the center hull the excluded set is the union of closed expanded
balls clipped to the hull. A pair intersects exactly when the center
distance is at most the sum of expanded radii. A common point can be
chosen on the center segment, which is inside the convex hull.
Each clipped ball is connected. Traverse this overlap graph and
retain the source IDs. Compare against strict overlap as a check for
connections supported only by tangency. Counts refer to the fixed
probe. They say nothing by themselves about the number of exits.

For the union's ten moments subtract the already bounded free moments
from the exact moments of the complete hull. Use the independently
reconstructed hull facets and an interior apex for the hull integral.
Verify the total volume and compare all ten moments against the sum
over the strict mesh. Keep the resulting dimensions separate from
those of any individual bank. These additional checks leave the
classification question open.

## What the paired comparison establishes

[BenchLab and notebook](../../docs/content/benchlab/synthetic/pathological_jittered_cube/dry_banks.md)
· [support and coverage](../../devtools/benchlab/dry_banks.py)
· [paired study](../../devtools/benchlab/lattice_banks.py)
· [tests](../../tests/test_dry_banks.py).

The independently checked coverage includes four dry tetrahedra on the
displaced lattice at 0.4 Å and 55 regular and 202 displaced tetrahedra
at 1.4 Å. No regular carrier is fully dry at 0.4 Å. Every expanded
ball belongs to the same overlap group even under strict overlap in
each of the four queries. The physical excluded volume greatly exceeds
the dry support. It also contains all the excluded parts of wet carriers.

| Lattice | Probe (Å) | Dry fraction of excluded set | Equivalent lengths of the entire excluded set (Å) |
| --- | ---: | ---: | --- |
| Regular | 0.4 | 0% | 16.956, 16.956, 10.834 |
| Displaced | 0.4 | 0.00587% | 17.228, 16.910, 10.801 |
| Regular | 1.4 | 28.41% | 16.281, 16.281, 10.682 |
| Displaced | 1.4 | 32.41% | 16.551, 16.318, 10.708 |

For the displaced small probe, the two dry components span **one**
long direction each. The four source quadruplets have affine rank one
at their regular sites. One bank uses sites 0, 25, 34, 43, 52 and the
other uses 9, 14, 19, 24. Rank here describes the nominal positions
of each quadruplet. Their displaced tetrahedra have strictly positive
volume. Site correspondence is by source ID with displacement strictly
below half the regular pitch. The small banks survive in the same
large-probe bank by exact quadruplet inclusion on the unchanged mesh.
The regular and displaced meshes can differ. Numeric bank IDs have
no cross-query identity.

## Reproduction and checks

From the checkout, set `T` to disposable scratch and choose a new file.

```bash
python -m devtools.benchlab.lattice_banks "$T/banks.json.gz"
python -m pytest tests/test_dry_banks.py tests/test_lattice_exposure.py
```

The [paired opening study](lattice_exposure.md) supplies four pinned
archives. Check their source records against the current query, including
each opening, witness, patch and public parent. For these single-parent
queries we reconstruct face incidence by atom triple. Check all dry
groups and edges including isolated cells. Separate closed boundary
faces by dry neighbor, flat neighbor and absent neighbor. The strict
registry returns before the compatibility lining helpers run. Never
interpret empty `dry_lining` as a measured zero. Generalizing this
comparison to several wet parents sharing carriers requires assigning
the contact to the appropriate local region.

Coverage trees follow lexical bank order and sorted quadruplets within
each bank. In preorder a null entry asks the verifier to bisect the
longest edge. An integer identifies a source atom whose expanded ball
contains all four piece vertices. Candidate blockers include nonvertices.
The verifier rebuilds every piece with the reference geometry routines
and rejects any incomplete, surplus or invalid record. The three
nonempty queries visited 166, 1115 and 6664 pieces respectively.
Coverage proves exclusion on each supplied support. Completeness of
the wet topology still relies on the original full-hull reference.

For a tetrahedron of volume `V` with vertices `p` and vertex sum `s`,
the first raw moment is `V s / 4`. The second is
`V (s sᵀ + sum of p pᵀ) / 20`. Sum exact rational moments before
diagonalizing the normalized covariance with the existing [bounded
shape procedure](opening_shape.md). Compare three lengths
`sqrt(12) σᵢ / (2 r)` and volume `V / (4 π r³ / 3)`. Equal-volume
boxes of sides (1, 1, 1), (4, 1/2, 1/2) and (2, 2, 1/4) check the
lengths and unresolved axes at ties. These are variance-equivalent
lengths. An actual section width or wall thickness needs a local
measurement. Equivalent lengths can exceed the coordinate range.

## Follow-up on the tube and groove

Retain dry components to track source atoms, adjacency and mergers.
Assess actual confinement on the boundary of the expanded balls
adjacent to the wet region. At the same probe radius, contrast a
transversely enclosed tube with a surface groove using the same
measured interval, section convention and lateral range on each
control. Seek obstacles that can be bypassed and continuous barriers
that prevent lateral exit. Report the unsupported stretches. Preserve
both dry and wet evidence and the current public results under #180.
The [completed local comparison](passage_banks.md) shows that
bypass and lateral confinement can coexist. No global volume
or dimension cutoff has been adopted.

## Delivery checks

Commit `03d258a` contains the study and replay archive. Commit
`ae86092` adds the public study and reader. The four profiles with
fresh Python queries, checks and serialization took 16.79 s elapsed
and 303804 KiB peak RSS on Ixtlilton in `MolI_dev@3.14`. This reuses
the saved wet integrals. The single idle-priority worker had limits
of 300 CPU seconds and 2 GiB address space. No new dependency.

The focused geometry and graph run passed 67 tests with both strict
backends. One existing `nonresident_passage` test skipped for lack of
an end-to-end fixture. Another 65 reader, reporting, documentation
and attribution tests passed. Ruff, bounded mypy, both indexes and
strict single-worker HTML passed. An isolated replay of the notebook
and archive downloaded from the local build reproduced the text and
figure byte for byte. The [normal checkpoint route](../forgejo_receiving_2026_11_20.md)
retains full-suite, distribution and platform qualification.
