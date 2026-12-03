# Molecular systems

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

## Molecular study units

The pilot covers one frame per structure. Each full molecular study unit
will have its own directory, notebooks, versioned inputs and biological context.
For each structure the unit will document the following choices and evidence.

- Structure source and revision, model/frame, assembly, chains and participants.
- Preparation, alternate locations, hydrogens, modifications, radii and probes.
- Independent annotations or experimental evidence appropriate to the question,
  with their uncertainty and limits.
- Reproducible original-method comparisons with compatible scientific meaning.
- For an ensemble or trajectory, frame selection and sampling context, keeping
  dynamic observations distinct from single-frame geometry.
