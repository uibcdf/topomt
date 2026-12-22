# Reuse vertices between cuts of a spatial power cell

21 December 2026 · [TopoMT #198](https://git.uibcdf.org/MolI/topomt/issues/198)
· [Previous one-cut optimization](../archive/dfnd_spatial_cut_intersections.md)

A clipped tetrahedral power cell keeps one homogeneous coordinate record
per vertex and uses integer IDs in its facet rings. Each plane evaluates
each live vertex once. Shared edges reuse their exact intersection within
the cut. Existing vertices on the cutting plane and coincident crossings
reuse the same cap IDs. The cap still follows the exact projected hull
order, including the tie order after a collapse to an interval or point.
Compaction discards retired coordinates when their inventory grows. The
final skeleton emits the vertices in their original first facet-appearance
order, with edges sorted by those IDs. [Rust implementation](../../devtools/benchlab/rust_clipping/src/lib.rs)

The comparison uses the standard SciPy/Qhull triangulation, a 1.4 Å probe
and the one-worker Rust strict query. The only changed code is in the
clipping companion. Both native builds use the same offline locked release
configuration. The protein frame and probe are fixed and each timed call
builds its own strict partitions. The timed strict-plus-public query
starts from an already prepared substrate and includes registration of the
public `Topography` result. Whole-frame preparation is outside that clock.

| Protein | Strict query, before → after | Strict plus public, before → after | Peak RSS, before → after |
| --- | ---: | ---: | ---: |
| 1CRN | 1.437 → 1.383 s | 1.589 → 1.534 s | 317.8 → 318.0 MiB |
| 2LYZ | 5.413 → 5.209 s | 6.048 → 5.857 s | 425.1 → 426.6 MiB |

Wall times are medians of four observations per variant, made in two
processes per variant on the same logical CPU. Each process made two
queries. The process order was baseline, candidate, candidate, baseline.
Median strict-query CPU time fell by 3.9% and 3.7%, respectively. The
small RSS increase includes input, substrate and fingerprint inspection.
[Run receipt](../evidence/indexed_spatial_clipping_2026_12_21.json)

The two meshes contain 48 spatial cells in 1CRN and 203 in 2LYZ at the tested
probe radius. The comparison checks every raw field of the wet graph and
the public result, plus separate fingerprints of the dry bank records.
These include dry tetrahedra, dry edges and their source atom mapping.
Spatial clipping also matched the old ordered skeleton on 1,852 sequences
of integer-plane cuts, including coordinates translated by $2^{79}$ and
$2^{140}$ lattice units. The Rust regression exercises a sequence of cuts
that leaves two rational endpoints after the clipped cell collapses.

## Reproduce the comparison

Build both native libraries using the [offline commands](corrections/validation.md#measured-rust-clipping-pilot)
and [install or expose the matching companion](../archive/dfnd_installed_rust_backend.md).
Use the source of this delivery for Python in both arms and set
`backend='rust'` with one worker. Read the same archived protein frame and
selection through `_pinned_pdb()` in `devtools.benchlab.protein_shared_faces`.
For each trial, construct a `DelaunayFlowNetwork` and run its strict query
with the two timed stages shown below. Reuse the prepared network for the
second run. Compare `fingerprints(topo)` from `devtools.benchlab.frame_preparation`
after the timed code. Run the baseline and candidate in separate processes
with the native library selected before the first query.

```python
from time import perf_counter, process_time

from topomt.dfnd import DFNDQuery
from topomt.dfnd.api import _topography_from_dfnd_result

query = DFNDQuery(probe_radius=0.14, connectivity_policy='shared_faces')
wall, cpu = perf_counter(), process_time()
raw = network.get_topography(query=query, backend='rust', workers=1)
strict_wall, strict_cpu = perf_counter() - wall, process_time() - cpu
topo = _topography_from_dfnd_result(str(pdb), network, raw)
total_wall, total_cpu = perf_counter() - wall, process_time() - cpu
```

Check the complete ordered owner geometry on the spatial supports selected
by the current baseline graph. Form `keys` from the local atom rows of
`network.tetra_atoms`, for the tetrahedron IDs retained under rule `spatial`
in `raw['raw']['region_graph']['cells']`. Receive the exact scaled sites
from `ProbeAtlas` and use the same saved arrays and `keys` for each arm.
Time construction separately from hashing with the existing support replay.

```python
from devtools.benchlab.atomic_supports import _direct
from topomt.dfnd.core._native_clipping import _load_installed_extension, _new_atom_frame
from topomt.dfnd.core.probe_regions import ProbeAtlas

atlas = ProbeAtlas(network.atom_coords, network.atom_radii, query.probe_radius)
frame = _new_atom_frame(_load_installed_extension(), atlas)
record, seconds = _direct(frame, keys, repeats=3)
```

Building the 203 selected 2LYZ supports directly took a median of
1.196 s before and 0.933 s after, a 22% reduction. The 2,592 retained
owners and 14,528 owner–vertex incidences match, including the exact
coordinates, ordering, connectivity and witnesses. The historical
full-query check stops at its archived substrate digest with both
libraries. The before/after experiment compares the complete output
on the same current substrate and checks the selected owner geometry
independently on the same exact input arrays.

The independent whole-hull reference also recovered both components and
both openings of `separated_gates`, checking six region witnesses and 12
hull-face witnesses. For `twin_hexagonal_pores`, it recovered two components
and four openings, with 274 region witnesses and 16 hull-face witnesses.
The strict Rust graph reproduced its Python counterpart, including all
176 coplanar overlaps. The focused run passed 90 Python tests and 15 Rust
tests. Rustfmt, Clippy, Ruff and both offline report checks passed.
