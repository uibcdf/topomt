---
summary: Reuse exact edge intersections across facets of a single spatial power-cell cut.
issue: https://git.uibcdf.org/MolI/topomt/issues/164
status: resolved
opened: 2026-12-03
closed: 2026-12-03
severity: medium
verification: measured
area: [dfnd, performance]
guard: tests/test_dfnd_shared_faces.py::test_strict_cell_fallback_uses_the_nonvertex_atom_and_locates_each_exit
normative:
blocked_by: []
supersedes: []
---

# Computing each spatial edge intersection once per cut

Two facets of a convex power cell meet on an edge. When a cutting plane
crosses that edge, both facets need the same rational point. The development
Rust kernel used to solve the intersection and normalize its homogeneous
coordinates twice. It now gives each vertex a local integer ID when
computing its signed plane value and indexes crossed edges by their unordered
endpoint IDs. Either orientation receives the same point. Both facets keep
their own vertex sequence. The section polygon receives the point once.
The map lives for the duration of that plane cut in that one cell. A plane
contact at an existing vertex continues through the tangent branch.
[Native implementation and tests](../../devtools/benchlab/rust_clipping/src/lib.rs)

The unit test cuts the unit tetrahedron at $x=1/2$. The previous
implementation constructed the three section vertices six times. The new
implementation constructs each once and recovers the exact triangular cap.
Existing controls cover point and line sections, tangency, emptiness, signed
large coordinates, and power cells with more than four competing atoms.

## Measuring the spatial construction

We selected every tetrahedron that required the exact spatial fallback at
1.4 Å on each pinned protein. Each version constructed the entire selection
three times on the same core. The table gives median wall seconds, excluding
planning and result inspection. Comparing ordered per-owner rational
vertices, vertex-to-region assignments and every canonical witness gave the
same fingerprints on both libraries.

| Protein | Spatial tetrahedra | Owner–vertex occurrences | Previous | Reuse | Time saved |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1CRN | 48 | 3,600 | 0.423 s | 0.277 s | 34.5% |
| 2LYZ | 203 | 14,528 | 1.659 s | 1.116 s | 32.7% |

We also measured the whole strict PDB-to-`Topography` query, with the
improved Python frame preparation fixed. Each binary ran in three fresh
interpreters on one core. Each interpreter then repeated the query once.
The peak process RSS over these lysozyme runs was 640 → 641 MiB.

| Protein | First query, previous → reuse | Repeated query, previous → reuse |
| --- | ---: | ---: |
| 1CRN | 4.53 → 4.29 s | 3.84 → 3.49 s |
| 2LYZ | 14.25 → 13.73 s | 13.78 → 13.13 s |

## Both optimizations on two cores

For the combined comparison we restored the previous Python geometry
initialization and used the previous binary. The optimized run used the
[shared face planes](dfnd_frame_geometry_preparation.md) and the new binary.
Both routes used two native workers on the same two physical cores. Each
revision received two fresh processes per protein with two subsequent queries
per process. Each call reconstructed the same frame. Repetition order was
reversed in the second pair. The memory column is the maximum observed
process high-water mark, including both threads.

| Protein | First query, previous → both | Repeated query, previous → both | Peak RSS |
| --- | ---: | ---: | ---: |
| 1CRN, 327 atoms | 4.38 → 3.81 s | 3.58 → 3.10 s | 441 → 438 MiB |
| 2LYZ, 1,001 atoms | 12.94 → 10.45 s | 12.19 → 9.90 s | 754 → 751 MiB |

An instrumented one-worker lysozyme query with both changes spent 13.54 s
in the public call. Receiving and preparing the frame took 3.59 s, including
2.68 s for geometry initialization and 0.090 s on the opposite-atom flags.
Constructing the strict graph took 7.92 s, including 6.27 s building exact
atomic supports. These are nested intervals. Each protein contributed one
conformation, so trajectory sampling and OpenMM coupling remain unmeasured.
[Inputs, hashes, matched repetitions and phase timings](../DFND/corrections/frame_preparation_2026_12_03.json)

## Scientific checks and reproduction

The optimized native kernel reproduced all 183 archived local validator
profiles and all six wet and dry tube profiles. On the independent whole-hull
controls, the six-atom split-gate case retained two regions and two openings
(6 region witnesses, 12 hull-face witnesses). The twin-pore case retained
two regions and four openings (274 region witnesses, 16 hull-face witnesses,
176 coplanar overlap polygons). Two native workers reproduced the serial
graphs. The molecular checks retained, among other results, all 5,781 dry
tetrahedra, 11,165 dry adjacencies and 794 dry interfaces in 2LYZ.
These protein comparisons check equivalence to the pinned results. The
independent physical certificates apply to the synthetic controls.

The selected public DFND, BenchLab, documentation and reporting suite passed
144 tests. It skipped the pre-existing end-to-end nonresident-passage
fixture. Running the selected graph and geometry tests inside the native
context passed 56 tests, and the Rust crate passed all ten of its tests.
The development release build reproduced the binary digest in the record.
Ruff, rustfmt, Clippy, the configured mypy target and the warnings-as-errors
Sphinx HTML build passed. Extending mypy to the four touched Python source
modules reported the same two missing SciPy stub imports on the baseline
and the candidate. The full project suite and installed native delivery
remain separate checks.

Build the [development extension](../DFND/corrections/validation.md#measured-rust-clipping-pilot)
from each recorded revision and select its path in a fresh interpreter.
The first command checks the complete query fingerprint on each timed call.
The remaining commands replay the physical references and both worker routes.

```bash
python -m devtools.benchlab.frame_preparation 2lyz --rust-library "$dfn_clip" --workers 2 --repeats 3 --check
python -m devtools.benchlab.check_shared_faces catalog --rust-library "$dfn_clip"
python -m devtools.benchlab.check_shared_faces separated_gates --rust-library "$dfn_clip" --compare-workers --worker-layout shared --check-reference
python -m devtools.benchlab.check_shared_faces twin_hexagonal_pores --rust-library "$dfn_clip" --compare-workers --worker-layout shared --check-reference
```

To reproduce the direct 3-D timing, start with the pinned frame and use the
probe as converted by the public query. In this example `network` is the
`DelaunayFlowNetwork` of the selected heavy protein atoms, and `library`
is the path to the chosen native binary. Set `case` to `'1crn'` or `'2lyz'`
for the selected input. Planning and checking the result
take place outside the timer.

```python
from time import perf_counter

from devtools.benchlab.rust_clipping import native_clipping
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery
from topomt.dfnd.core.probe_regions import ProbeAtlas

query = DFNDQuery(probe_radius=puw.quantity(1.4, 'angstroms'), connectivity_policy='shared_faces')
atlas = ProbeAtlas(network.atom_coords, network.atom_radii, query.probe_radius)
keys = []
for tetrahedron in network.tetra_atoms:
    ids = tuple(sorted(map(int, tetrahedron)))
    planes = atlas.planes(ids)
    if planes and atlas.region_plan(ids, planes)[0] == 'spatial':
        keys.append(ids)

expected_count = {'1crn': 3600, '2lyz': 14528}[case]
with native_clipping(library) as build:
    for _ in range(3):
        start = perf_counter()
        supports = build(atlas, keys)
        print(perf_counter() - start)
        count = sum(len(vertices) for s in supports.values() for vertices in s.cells.values())
        assert count == expected_count
        del supports
```
