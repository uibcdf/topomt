# Certify capacity peaks and throats on an axial support

**21 December 2026 · [#178](https://git.uibcdf.org/MolI/topomt/issues/178)
and [#179](https://git.uibcdf.org/MolI/topomt/issues/179).**

The [axial capacity query](../../docs/content/user/reading_topography.md#locate-a-chamber-peak-and-the-throat-between-chambers)
starts from a registered strict parent with two physical openings.
It uses the opening chord as a proposed axis and checks the geometric
conditions needed to certify it. Result positions, intervals and
path witnesses use nm. Core and throat fields carry the captured
model, mesh, probe and input identity.

## Certificate

Project atom centers onto the plane perpendicular to the chord and
group sites by their exact axial coordinate. A strictly contained atom
ball stays contained as the same probe radius is added to both
radii. It can be dropped from clearance comparisons while keeping
its original carrier and source ID. The effective atoms must form
matching transverse rings, including both end stations. Each ring
has one atomic radius and each of its sites has the same distance
from the axis. All original atom centers define the projected hull.

Clip the exact planar Voronoi cells of the common projected ring
to that hull. On each retained cell the squared distance to its
site is strictly convex and its maximum occurs at a vertex. Check
that every vertex is within the on-axis squared ring distance
and that the axis is the unique maximizer. The resultant bound
holds on every full transverse section. The axis attains the bound
for every ring. Thus the clearance in a section is bounded above
by the on-axis clearance and equals it on the axis.

Along the axis, a ring at station $t_i$ gives clearance
$\sqrt{\rho^2+L^2(t-t_i)^2}-r_i$. Since $\rho^2$ is common, two
ordered rings change their clearance ordering at most once. Require
each ring to be the strict limiter at its own station. Between
two neighboring stations, the only active rings are that pair,
and their unique crossing gives the chamber peak. Exact square
comparisons bisect the crossing and produce outward position
and radius intervals. A between-chamber ring gives a throat. Paths
inside the hull must cross its plane, whose unique clearance
maximum is on the axis. The axial witness can approach that limit
from below. At equality the probe is in contact and strict passage
is closed.

For each throat, rerun strict DFND at outward binary64 probes
straddling the certified limit, reusing the original mesh. Trace
the passing graph and record the separated owners at failure.
Path geometry accompanies those mesh-local witnesses. A proposed
prefix detour must stay in the hull and clear all atoms at the
upper radius bound before it rejoins the axial path. It then
reaches the same limiting point as the axial route. Both polylines
therefore have the same limiting capacity.

Each core reports its adjacent first-join bounds and prominence,
defined as capacity minus first-join radius. A strict cut at a
specified intermediate radius retains the whole wet component
of the core, including its original-region and opening incidence
on that query. This cut gives spatial support for the core
independently of the position of its peak.

## Reproduced two-chamber geometry

The [analytic reference](tube_core_fields.md#reference-and-measurement)
uses symmetry and the independent radius equations. The
[power-cell validator](../../tests/test_feature_axial_capacity.py)
confirms that there are two finite regions just below the peak
capacity and none at the next test radius on both inputs. It
also confirms strict passage and separation at the two throat
probes and checks both route witnesses segment by segment.
The original model has twelve sites. Four additional strictly
contained balls create the second mesh without changing clearance.

| Quantity | Both physical results |
| --- | --- |
| Capacity peaks | $x=\pm3.237621055$ Å, $y=z=0$ |
| Peak capacity | 3.088468444 Å |
| Prominence | 0.910167585 Å per core |
| Throat | $(0,0,0)$, limited by atoms 4, 5, 6 and 7 |
| Limiting throat capacity | 2.178300859 Å |
| Passing / failing receipt | `0.21783008588991062` / `0.21783008588991065` nm, adjacent binary64 radii |

At the narrow passing probe the shortest DFN witness has four
crossings in the original mesh and six in the mesh with buried
atoms. The two geometric path witnesses coincide across the
meshes. Core support at the intermediate probe has six native
regions per core on the original mesh and four on the buried-atom
mesh. Graph counts, coordinates and probe thresholds describe
different parts of the evidence. The uneven-ring control reports
unavailability of the axial certificate on an accessible channel.

### Query cost and backend agreement

Ixtlilton, `MolI_dev@3.14`, one CPU and one numerical thread.
Capture includes SciPy/Qhull and the strict graph. The axial
query times are medians of three calls on a captured result.
Rust and Python agree on all scientific fields on each mesh.
The same inputs retain their original wet, dry and registry state.
The isolated Rust companion had SHA-256
`9b250c00b309b999c4c84cae6e409c9fcfd4875c00614ff8859fcc54676f1069`.

| Input | Capture Python / Rust (ms) | Axial query Python / Rust (ms) |
| --- | ---: | ---: |
| Original | 100.5 / 46.6 | 120.3 / 91.7 |
| Buried balls | 112.4 / 73.2 | 256.6 / 156.1 |

Peak RSS was 174,332 KiB including imports, capture and queries
through both backends. The query includes the exact certificate,
the core support and throat observations, and the path check.

### Verification

The focused suite passed 68 tests, including the independently
checked tube thresholds, the reader example, the earlier axial
and sampled capacity queries, and the wall and passage controls.
Ruff, targeted mypy and both development indexes passed.

A wheel built from `8aeaae55bb39398ff8196b2f4fb593e79f482318`
passed six installed axial tests with the two clipping backends.
Its three runtime modules matched their source bytes. Wheel SHA-256
`a300a34c2afeb8506052581fb340e6ffbd6495dbdad84aebca5817e7fc06585a`.
The build used Versioningit 2.3.0 from the existing auxiliary
development environment. The checkout generated its version module
during the isolated build, which accounts for the `.dirty` suffix.

The strict serial Sphinx build and local link check passed for
the same source commit. They covered 549 pages and 240,295 links.
Notebook execution was disabled for HTML. The axial reader example
passed in both the source and installed test panels. Full-suite
and public distribution qualification retain separate checkpoints.

This qualification covers the matched-ring axial geometry.
Other profiles retain the [sampled capacity query](tube_core_fields.md#registered-capacity-motifs-and-interior-joins)
and need a certificate appropriate to their support. Registration
of a nested feature requires its independently delimited extent
and a supported relation to the parent.

The [chamber option](axial_chamber_motifs.md) uses the same
physical throat to return both clipped motifs at the captured
probe, their original mouths and the intervening portal.

## Ordered rooms at the captured probe

`get_feature_axial_capacity(feature_id, include_chamber_chain=True)`
adds a read-only `chamber_chain` to the same attributed result. It
requires the complete matched-ring certificate and its strict reprobes.
The default and the existing `include_chambers=True` path omit this
additional partition. Request both only to inspect both measurements.

The [chain reader](../../topomt/dfnd/feature_axial_chain.py) constructs
all transverse planes from the rational throat stations and opening
chord. The [joint arrangement](../../topomt/dfnd/feature_joint_partition.py)
uses the captured radius. It integrates the actual free interface polygon
when an area is requested. This cost stays off the general junction and
joint-partition paths. The explicit backend follows the opening, station
and ownership lookups. SciPy/Qhull remains the reference mesh.

1. Match canonical planes to throat indices by exact station. The
   integer normals can have different scales. Sorting plane records
   by their integer coefficients need not reproduce the axial order.
2. Require one connected part per core, a single blocked portal
   per plane and no residual bypass. In axial order the witness of
   core `i` must lie on the positive side of the first `i` planes
   and the negative side of every subsequent plane. Its complete
   vector of signs must identify exactly one part.
3. Check the original opening IDs at the two ends independently.
   Store registered Mouth IDs in the same order, allowing `None`
   where the physical opening has no public Mouth. Interior rooms
   have two empty exterior lists. Each portal must connect precisely
   the preceding and following rooms. Its index also selects the
   corresponding throat and limiting atoms. Both rooms reference
   this index with opposite sides. Tied joins stay in the core record.
4. Require strictly positive lower bounds for the room volumes and
   portal areas. The clipped contributions must conserve each original
   wet region. The [guard](../../tests/test_axial_chamber_chain.py)
   also checks the total against the separate center-volume query.
   If the topology fails these requirements the chain is `unavailable`.
   An uncertain bound or core assignment gives `unresolved`. Both
   return a reason, empty room and portal lists and no partition key.
   The outer capacity result keeps its own status.

Part IDs only identify pieces within the result and partition key.
Core indices and portal indices follow the directed axis, independent
of the order of the local pieces. Neither these IDs nor the order of
planes establishes identity across captures. See the
[four-room example](../../docs/content/benchlab/synthetic/two_chamber_tube/axial_chain.md)
and the separate [registration operation](registered_axial_chambers.md#registering-the-complete-chain).
