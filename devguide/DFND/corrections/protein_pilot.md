# Strict DFND on protein structures

The first molecular pilot asks whether we can accelerate the strict DFN while
preserving its local regions, face patches, rational witnesses, openings and
public feature identities. A separate question is whether a region reported
by a second method occupies some of the same tetrahedra.

## Inputs and comparison

The local CASTpFold collection contains 89 archives. OpenCASTp uses this
collection in its own server equivalence studies. Here only the PDB member
supplies input. Both molecular analyses run locally. Their output is independent of the archived server
answers. [Source archives](../../../topomt/data/CASTpFold_server)

| Archived PDB | Selected structure | Included heavy atoms |
| --- | --- | ---: |
| 1CRN, crambin | Chain A, 46 residues, single structure, all coordinate records | 327 |
| 2LYZ, hen egg-white lysozyme | Chain A, 129 residues, single structure, protein selection excluding 101 crystallographic waters | 1,001 |

Neither PDB has alternate locations in the selected atoms. Both runs use
MolSysMT van der Waals radii, the first frame, hydrogen exclusion and a
1.4 Å spherical probe. The driver checks the PDB digest. It passes the DFND
network's selected coordinates, radii, source atom indices and received
probe directly to OpenCASTp in nm.
The model digest covers the ordered source indices (little-endian int64),
followed by the coordinates and radii (little-endian float64 in C order).
The probe is recorded separately. [Replay driver](../../../devtools/benchlab/protein_shared_faces.py)

DFND uses `shared_faces` inside the closed hull of the atomic centers.
OpenCASTp uses its public `analyze` with the `literature` pocket definition,
Python backend and one worker. Its weighted mesh and pocket/mouth construction
differ from the ordinary Delaunay carriers and strict probe-center components
in DFND. A carrier match means that the **same four source atoms** define a
tetrahedron belonging to both reported features. It supplies a location in
common. It cannot establish equal free volume, identical boundaries or a
ligand-binding function. Each code's simplex indices are local to its mesh.
[OpenCASTp source](https://git.uibcdf.org/MolI/opencastp/src/commit/dcf3228c9597351420cd6a3b58b7768f267d2e44)

## What changed in the calculation

We profiled every ninth tetrahedron of 1CRN in mesh order with Rust clipping.
In 221 tetrahedra, before the change, the search for intruding atoms accounted
for 1.13 s of 3.26 s of instrumented time. Building atomic supports took
2.02 s including the subsequent clipping. These times describe this sampling
and instrumentation.

- The comparison of two atom powers at a rational point cancels the common
  squared norm. Clearing the point denominator once reduces each further
  comparison to integer products, additions and a strict inequality.
- For an atomic edge, triangle or tetrahedron, take the smallest over its
  vertex atoms of their maximum corner power. An atom exceeding this bound
  at every corner loses to the same vertex atom everywhere by affine
  interpolation. The search takes the union of the bounded corner lists,
  retaining all equalities and the original order for tied owners. Corners
  reuse bounded, cached lists. Constructed overlap polygons retain their
  exhaustive search.

Neither optimization rounds a power difference, applies a distance cutoff,
or assumes that the four vertex atoms are the only obstacles. The public
Python route and the optional development Rust clipping kernel both use them.

The same 221-cell profile after the change took 1.84 s. Of that, 1.72 s
was spent building atomic supports. The Rust clipping wrapper took 0.81 s,
including 0.44 s inside the compiled function. A next experiment can keep
clipped vertices in their exact native representation through the free-edge
predicate, returning the required witnesses and incidences once per support.
The [subsequent support study](../../archive/dfnd_support_acceleration.md)
implements this native calculation, tests which clipped supports can be skipped
entirely and checks the complete wet and dry graphs on both structures.

### Where a whole frame spends time

We timed one complete 1.4 Å query per protein at revision `6c9948a`,
on one core with the same Rust extension and the same inputs as the latency
comparison. The received model, complete scientific graph and public feature
identity digests matched the archived values for both frames.

| Protein | Public query (s) | Constructing edges, faces and tetrahedron supports (s) | Of that, calls into the Rust clipping function (s) | Classifying cells eligible for the dry filter (s) |
| --- | ---: | ---: | ---: | ---: |
| 1CRN | 8.10 | 4.95 | 2.26 | 0.13 |
| 2LYZ | 27.17 | 18.01 | 7.20 | 0.41 |

The [protein replay](../../../devtools/benchlab/protein_shared_faces.py) timed
the public call. Within it, we accumulated wall time around `ProbeAtlas._build`
and the extension's `clipped_skeletons` call. The latter includes PyO3's
transfer of the arguments and returned values. Reconstructing Python fractions
from the returned homogeneous coordinates happens afterward.
We also timed each `ProbeAtlas.regions` call by
tetrahedron ID. After the query we applied the two exact coverage tests from
[the dry-filter proposal](../../pending_proposals/dfnd_dry_tetrahedron_prefilter.md)
to identify 1,277 and 3,913 of those calls. The last column sums their time
starting after face planes are available. These columns overlap.

Local support construction accounts for 61% and 66% of the public query on
these frames. This makes strict vertex and edge clearance and grouping the
connected free vertices worth testing inside Rust, while the clipped coordinates
are still available as exact integers. The eligible dry cells already take
little time at the current classification stage. The later
[paired filter trial](../../pending_proposals/dfnd_dry_tetrahedron_prefilter.md#paired-protein-timings)
measures the gain at this stage and checks that all dry banks survive.

## Single-core latency

The clock starts just before `get_topography` and stops when public
Topography returns. This includes PDB receiving, the mesh, the strict graph
and public features. Imports, extracting the PDB from the ZIP, loading
the optional Rust library, hashing and the comparison with OpenCASTp are
outside that interval. Each trial ran in a fresh Python 3.14.10 process on
one pinned logical CPU, with one worker, one numerical-library thread,
niceness 10 and a 4 GiB address-space ceiling. Baseline and optimized runs
used the same environment, driver and compiled extension for each clipping
mode. The baseline geometry source is TopoMT commit `950fc54`, and the
optimized implementation is `2e1f272`.

| Protein | Clipping | Baseline median (s) | Optimized median (s) | Elapsed time saved |
| --- | --- | ---: | ---: | ---: |
| 1CRN | Public Python | 24.60 | 19.84 | 19.4% |
| 1CRN | Development Rust | 12.87 | 8.13 | 36.9% |
| 2LYZ | Development Rust | 73.89 | 27.64 | 62.6% |

Each median spans three separate processes. Peak process RSS stayed below
367 MiB on 1CRN and 599 MiB on 2LYZ. Every comparison preserved the digest
of the complete graph including witnesses and work counters, and a separate
digest of the promoted feature identities. The 183 stored local reference
partitions also matched with both Python and Rust clipping.

The targeted DFND suite passed 142 tests with one existing skip. The
six-atom two-worker smoke also preserved the serial graph and public parents.
It checked that a worker could receive the changed cached geometry. All
protein timings above use a single worker.
The individual timings and memory readings, graph and public-identity
digests, software fingerprints and all OpenCASTp carrier matches are
available in the [machine-readable record](protein_pilot_2026_12_02.json).

OpenCASTp's public `analyze` took 0.72 s on 1CRN and 2.24 s on 2LYZ in
the recorded comparison calls. Its clock starts with the selected arrays
already in memory. These timings and the DFND file-to-Topography timings
measure different operations.

## Location and topology

| Structure | Finite DFND graph | DFND public parents | OpenCASTp features |
| --- | --- | --- | --- |
| 1CRN | 1,982 cells, 178 region nodes, 252 face patches, 9 hull openings | 9 pockets, 1 void | 1 pocket, 1 void |
| 2LYZ | 6,466 cells, 769 region nodes, 1,094 face patches, 22 hull openings | 22 pockets, 10 voids | 6 pockets, 10 voids, 1 channel |

On 1CRN, one of the nine carrier tetrahedra of OpenCASTp's void belongs to
DFND's closed component 10. Two of its pocket's three tetrahedra belong to
DFND pocket 2. The additional eight DFND pockets each have one opening on
the declared hull.

On 2LYZ, 15 of 17 OpenCASTp features share at least one occupied carrier
with DFND. Nine of ten OpenCASTp voids have a match to a closed DFND
component. OpenCASTp pockets 1 and 3 both intersect DFND component 1 by
this criterion. Its two-mouth channel shares six of its 14 tetrahedra with
DFND component 8, which has one hull opening. OpenCASTp void 5 and pocket 5
have no four-atom carrier match. Different triangulations can cover the same
space. This comparison does not resolve physical connectivity at these two
mouths or assign false positives to either method. The synthetic catalog
remains the independent check on local incidence. A whole-protein
reference certificate and protein-trajectory throughput are still unmeasured.

## Replay

Run the driver in the local development environment. OpenCASTp must be
importable to request the comparison. Omit `--rust-library` for public
Python clipping. The [Rust pilot instructions](validation.md#measured-rust-clipping-pilot)
build the extension separately. With `--check`, the replay verifies the
input and probe, complete graph, public identities and, when requested,
OpenCASTp feature locations against the dated record.

```bash
python -m devtools.benchlab.protein_shared_faces --system 1crn --opencastp --check
python -m devtools.benchlab.protein_shared_faces --system 2lyz --opencastp --check --rust-library "$dfn_clip"
```

The December 3 replay checks the previously recorded strict graph, public
identities and full dry-bank geometry on these same inputs. See the
[ordinary Python implementation](../../archive/dfnd_python_planar_clipping.md)
and the [native kernel and worker comparison](../../archive/dfnd_shared_supports_workers.md)
for the subsequent timings and commands.

The December 3 [geometric work reduction study](../../archive/dfnd_repeated_geometry_work.md)
compares later changes to the public Python path and the volume preparation
shared with the Rust pilot. It includes matched timing with frozen binary
geometry, full raw records, ordered public features and dry banks.
