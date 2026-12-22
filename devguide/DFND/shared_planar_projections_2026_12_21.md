# Reuse exact Cartesian vertices between power cells on a triangle

21 December 2026 · [TopoMT #198](https://git.uibcdf.org/MolI/topomt/issues/198)
· [Spatial clipping follow-up](indexed_spatial_clipping_2026_12_21.md)

The atomic triangle clipper computes each owner's polygon from affine
power differences at the corners. When a vertex lies on a triangle side,
its defining constraints are that side and equality of the powers of two
sites. An interior vertex lies at the intersection of two independent
power bisectors between three sites. Starting from a different owner
changes the two equations used for the interior intersection but gives
the same equal-power point. A strict crossing ensures a unique point on
the triangle. The key is the sorted owner set for two bisectors, or the
sorted owner pair and the triangle side for a side–bisector intersection.
A higher-order tie can still have more than one such key. The
existing skeleton assembly joins identical normalized Cartesian points.

An original corner keeps its index and uses the corresponding power
difference directly. Other vertices use the same homogeneous barycentric
intersection as before. The cache only holds final projected vertices
within one triangle. The exact point representation, owner and edge order,
and strict contact decisions carry through to the original skeleton
assembly. [Rust clipper](../../devtools/benchlab/rust_clipping/src/planar.rs)

## Measurements on pinned frames

| 2LYZ atomic support | Number retained | Native construction before | Native construction after |
| --- | ---: | ---: | ---: |
| Edges | 469 | 0.148 s | 0.146 s |
| Triangles | 1,959 | 1.639 s | 1.134 s |
| Tetrahedra | 203 | 0.849 s | 0.854 s |

Triangle construction took 31% less time. Its 25,535 owner records and
66,033 owner–vertex incidences match exactly. Across all three arities,
the ordered owner geometry, normalized Cartesian coordinates, adjacency
of the free regions and canonical witnesses reproduce the baseline hashes.
The triangle timings explain the observed improvement in the full strict
calculation. The edge and tetrahedron timings overlap between repetitions.

| Protein | Strict query, before → after | Strict plus public, before → after | Peak RSS, before → after |
| --- | ---: | ---: | ---: |
| 1CRN | 1.298 → 1.104 s | 1.442 → 1.246 s | 317.9 → 318.5 MiB |
| 2LYZ | 4.944 → 4.467 s | 5.573 → 5.128 s | 427.0 → 428.1 MiB |

Each time is the median of four observations on Ixtlilton in
`MolI_dev@3.14`, using one logical CPU, one DFND worker and one numerical
thread. The public timings start from a prepared SciPy/Qhull substrate.
Receiving the molecular system and preparing its mesh have separate
costs. Strict query CPU times fell by 15% and 10%, respectively.
The raw result, dry bank records and promoted `Topography` fingerprint
match in both proteins. Peak RSS is the maximum over both processes of
each arm and includes input, preparation and result checks.
[Timing and equality receipt](../evidence/shared_planar_projections_2026_12_21.json)

A replay of the archived 2PK4 input with the same new Rust clipper
reproduces the earlier feature, opening, wet graph and dry graph
fingerprints separately for both SciPy/Qhull and the experimental T-Rux
receiver. The timing comparison above fixes the SciPy substrate in both
arms. [Previous 2PK4 receiving evidence](trux_opt_in_2pk4_2026_12_21.md)

The independent whole-hull check on `separated_gates` confirms two regions
and two openings, with six region witnesses and 12 hull-face witnesses.
On `twin_hexagonal_pores` it confirms two regions and four openings,
with 274 region witnesses and 16 hull-face witnesses. Python and Rust
agree on both strict graphs, including the 176 coplanar overlaps of the
twin-pore case. The Rust unit suite includes power cells sharing one
interior vertex and three side vertices on a triangle translated by
$2^{83}$ lattice units. It compares the ordered result to exact Cartesian
clipping and verifies that those intersections share projection keys.
The focused run passed 90 Python and 16 Rust tests, plus rustfmt,
Clippy, Ruff and both offline report checks.

## Reproduce the comparison

Build the [old and new native companions](corrections/validation.md#measured-rust-clipping-pilot)
and expose one binary at a time in the same Python checkout. For the
complete strict query from a prepared SciPy substrate, use the pinned
1CRN and 2LYZ frames and timed calls from the
[spatial clipping comparison](indexed_spatial_clipping_2026_12_21.md#reproduce-the-comparison).
The probe is 1.4 Å and the Rust query uses one worker. Each process prepares
the substrate once and then makes two independently computed strict
queries. The before/after order is baseline, candidate, candidate,
baseline on one CPU. Compare the raw and public fingerprints and the
separate dry records after each timed call.

For the direct support replay, collect the support keys for which the
current baseline `_NativeProbeAtlas._build()` returns an `_AtomicSupport`
during the one-worker 2LYZ query. Store them in first request order with the
atlas's exact lattice coordinates, squared radii and selected site
indices. For each arity, pass the same arrays and ordered keys to
`devtools.benchlab.atomic_supports._direct()` in both builds. This times
native support construction separately from the full ordered owner
geometry and witness fingerprint. The current baseline graph supplies
the support inventory, including its covered-support filter.
