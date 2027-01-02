# Molecular systems

For an atom-by-atom comparison of DFND and OpenCASTp, follow a
[probe between two local pockets in 2PK4](2pk4/matched_regions.md)
or check the [second opening at the biotin site in 1STP](1stp/matched_regions.md).
Each study tests the same protein with three radius profiles and
uses an independent reference for connectivity.

The [matched molecular panel](static_comparison.md) reproduces
strict DFND and OpenCASTp on 1CRN, 2LYZ and 2PK4 with the same
prepared arrays in each pair. It also checks the original
2PK4 CASTp archive, hull-opening areas and probe fit at the
deposited ligand positions.

## A first test on two proteins

Can the strict probe-center network resolve a whole protein, and where do
its regions coincide with those of another method? We ran DFND and local
OpenCASTp on the same heavy protein atoms, van der Waals radii and 1.4 Å
probe in two archived crystal structures. The controlled synthetic systems
supply independent geometric references for the algorithm.
[Synthetic collection](../synthetic/index.md)

| Protein and input | Strict DFND in the atomic-center hull | OpenCASTp, literature definition |
| --- | --- | --- |
| Crambin, 1CRN, 327 atoms | 9 pockets, 1 closed region | 1 pocket, 1 closed region |
| Hen egg-white lysozyme, 2LYZ, 1,001 atoms, crystallographic waters excluded | 22 pockets, 10 closed regions | 6 pockets, 10 closed regions, 1 channel |

We checked the locations by matching tetrahedra with the same four source
atoms in the two meshes. Both OpenCASTp features in crambin share such
tetrahedra with the corresponding DFND pocket or closed region. In lysozyme,
15 of 17 OpenCASTp features share at least one tetrahedron with a DFND
component. The two-mouth OpenCASTp channel shares six tetrahedra with a DFND
component that has one opening on the atomic-center hull. This is a specific
place to examine how the methods define access. Shared tetrahedra alone
cannot establish identical accessible volume or a physical path through
both mouths.

The replay uses both public analysis entry points and checks the archived
input. The development record retains per-feature matches, timings, source
identities and replay instructions.
[Replay driver](https://git.uibcdf.org/MolI/topomt/src/branch/main/devtools/benchlab/protein_shared_faces.py) ·
[Development record](https://git.uibcdf.org/MolI/topomt/src/branch/main/devguide/DFND/corrections/protein_pilot.md)

A follow-up timed the full query after introducing exact face-coverage tests
and a development Rust kernel for connected free regions. The comparison
checks every rational witness, opening, public feature identity and dry bank
against the same protein inputs. [Single-core study](https://git.uibcdf.org/MolI/topomt/src/branch/main/devguide/archive/dfnd_support_acceleration.md)

The ordinary Python implementation now carries planar intersections through
successive cuts as exact integers with a common denominator. In a separate
development experiment, two threads can also build different supports of
the same frame in Rust. Each edge and face is built once, even when two
tetrahedra in different batches need it. The measurements distinguish the
first query in a process from later queries on the same coordinates.
[Python timings](https://git.uibcdf.org/MolI/topomt/src/branch/main/devguide/archive/dfnd_python_planar_clipping.md) ·
[Single-frame worker comparison](https://git.uibcdf.org/MolI/topomt/src/branch/main/devguide/archive/dfnd_shared_supports_workers.md)

The two sides of a triangular face can see different atoms. DFND now builds
the supporting plane once while retaining the separate diagnostic for each
side. The Rust kernel also reuses the exact point where a plane cuts an edge
shared by two facets of the same polyhedron. Together these changes reduced
the median time of a repeated strict query with two cores from 3.58 to 3.10 s
for crambin and from 12.19 to 9.90 s for lysozyme. Each of the four repeated
queries rebuilt the same frame. The comparisons preserved the complete wet and
dry graphs, including the 5,781 dry tetrahedra and their 11,165 adjacencies
in lysozyme.
[Face diagnostics](https://git.uibcdf.org/MolI/topomt/src/branch/main/devguide/archive/dfnd_frame_geometry_preparation.md) ·
[Exact intersections and whole-query timings](https://git.uibcdf.org/MolI/topomt/src/branch/main/devguide/archive/dfnd_spatial_cut_intersections.md)

Of the 6.14 s spent constructing exact supports in a subsequent lysozyme
query, 4.46 s went to triangular faces. In a direct timing experiment,
constructing the 1,959 faces that required clipping took
4.29 s on one core. Expressing the cuts in the triangle's own coordinates
reduced this to 1.91 s and recovered all 66,033 vertex occurrences across
atom-owned polygons. With this change and an exact native search for nearby
atoms, a repeated complete lysozyme query on two cores took 7.86 s, down
from 10.45 s in the matched runs. Crambin took 2.33 s, down from 2.94 s.
[Edge and face construction](https://git.uibcdf.org/MolI/topomt/src/branch/main/devguide/archive/dfnd_native_atomic_supports.md) ·
[Atom search and complete-query results](https://git.uibcdf.org/MolI/topomt/src/branch/main/devguide/archive/dfnd_native_lower_power_search.md)

## Molecular study units

The focused pilots cover one frame per structure. Each records a distinct
geometric question before the broader molecular comparisons.

```{toctree}
:maxdepth: 1

static_comparison
provider_comparison
provider_comparison_20
1brq/index
1crn/index
1hel/index
1hfc/index
1hiv/index
1ifb/index
1rop/index
1snc/index
1stn/index
1stp/index
2ifb/index
2lyz/index
2pk4/index
3phv/index
3ptb/index
4ca2/index
4phv/index
5cna/index
5dfr/index
8rat/index
```

A full molecular study documents the following choices and evidence.

- Structure source and revision, model/frame, assembly, chains and participants.
- Preparation, alternate locations, hydrogens, modifications, radii and probes.
- Independent annotations or experimental evidence appropriate to the question,
  with their uncertainty and limits.
- Reproducible original-method comparisons with compatible scientific meaning.
- For an ensemble or trajectory, frame selection and sampling context, keeping
  dynamic observations distinct from single-frame geometry.
