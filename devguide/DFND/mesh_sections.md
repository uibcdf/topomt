# Does a new triangulation change the physical wall?

**15 December 2026 · [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The groove has 40 atoms with positive wall area at a probe radius of
2.2 Å. Each triangulation puts 28 atoms at vertices of wet tetrahedra.
Only 18 of those 28 contribute positive area. The vertex lists share
24 IDs and have four unique to each. Even the same support count can
give different answers about which atoms face the probe.

## What would a vertex list miss?

Let $V$ be the union of the four source IDs of **every** wet
tetrahedron in the finite parent. Let $A$ contain all atoms with
positive area $W_i$ on the limiting wall for the probe center. Report
$100 \sum_{i\in A\setminus V} W_i / \sum_{i\in A} W_i$ on the entire
hull. For these uniform-radius systems the fraction is identical on
the original atomic surfaces. For mixed radii the
[per-atom conversion](limiting_contacts.md#definition-and-units)
has to precede the sums. The last column counts vertices without
positive area. It leaves point and curve contacts open.

| System | Probe (Å) | Mesh | Wall atoms | Wet vertices | Missing atoms | Missing wall | Vertices without area |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| Groove | 1.4 | SciPy | 60 | 41 | 19 | 16.17% | 0 |
| Groove | 1.4 | TetraRex | 60 | 39 | 21 | 18.18% | 0 |
| Groove | 2.2 | SciPy | 40 | 28 | 22 | 23.83% | 10 |
| Groove | 2.2 | TetraRex | 40 | 28 | 22 | 22.74% | 10 |
| Regular lattice | 0.4 | SciPy | 61 | 61 | 0 | 0% | 0 |
| Displaced lattice | 0.4 | SciPy | 61 | 61 | 0 | 0% | 0 |

### Two distinct questions

A contact near $(-8.44819042,-1.37024875,4.80843336)$ Å on the
groove with a 2.2 Å probe is a useful example. The wall belongs to source atom
**73** (zero-based). SciPy places that limiting center inside
$(35,71,73,80)$. The alternative tetrahedron is $(35,89,91,98)$.
Both include the approach to that contact. Use the stored
rational bracket to reproduce this result. The coordinates printed here
are rounded and can move a point across the sphere.

The regular lattice illustrates a different distinction. Every atom
with positive wall belongs to the union of wet tetrahedra. For 48 of
234 chords the contacted atom is absent from **all local carriers**
verified at that chord. Ten chords have more than one verified carrier.
Selecting only four vertices around a given center can miss a contact
even when taking the full union happens to work.

### Which observations survive a change of mesh?

| Groove probe (Å) | Wet tetrahedra, SciPy / alternative | Wet nodes | Openings | Chords, original / shifted | Changed carrier lists | Contacted atom absent locally, SciPy / alternative |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1.4 | 62 / 63 | 64 / 64 | 1 | 100 / 100 | 179 of 200 | 98 / 89 |
| 2.2 | 33 / 34 | 33 / 34 | 1 | 68 / 70 | 133 of 138 | 108 / 110 |

Both probes reproduce the public pocket and its mouth, all seven
stations, first-event rays, reachable openings and lateral exits.
All aperture intervals overlap within each physical band. The wall,
contact and free-volume integrals reproduce the [fixed sections](wall_sections.md).
This supports the observed access. The public pocket label still
requires the separate morphological review in #180.

### Lattice controls

At 0.4 Å both SciPy records check all seven stations and all 49 openings
against their own original references. The central positions, directions,
probe and cuts are fixed. Moving the atoms changes the hull
and the areas. Compare each
to its own [uncut measurements](lattice_exposure.md).
The regular lattice registers a percolating feature. The displaced
one registers a channel with 49 mouth children. Both admit the
previously verified positive-octant escape. Matching the public labels
to their historical records leaves the scientific distinction open.

| Lattice | Wet nodes | Center volume (Å³) | Center wall (Å²) | Free hull (Å²) | Chords, original / shifted | Local misses |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Regular | 160 | 1408.953531 | 691.357143 | 317.037897 | 122 / 112 | 48 |
| Displaced | 468 | 1434.753991 | 714.993906 | 322.981830 | 122 / 121 | 68 |

**Incomplete alternative on the regular lattice.** The symbolic mesh
had 140 rows, 186 wet nodes and 49 openings. Its local partitions and
the frozen station and opening observations passed. During strip
integration, `opening_bands.slices` called `exposed_walls._area`, which
raised `ArithmeticError('Unresolved surface area')`. This check rejects
a negative upper endpoint or excessive interval width. The exception
does not distinguish those causes. The unrecorded strip and endpoints
remain unknown. Neither the area comparison nor the alternative chord
locations are qualified. Only the SciPy lattice results enter the
archive. The displaced lattice used SciPy alone.

**Follow-up under [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The [planar replay](lattice_opening_bands.md) reproduced a width
failure on two legal triangles. Direct area evaluation on a proven
free triangle now passes all 232 candidate triangle supports with the
original budget. The 49 physical aperture profiles agree on both grids.
The old provider run remains incomplete. There is no evidence here of
a provider defect or a failed wet connection.

## What actually tests the mesh?

The [comparison](../../devtools/benchlab/mesh_sections.py) uses the
[original transects](../../docs/content/benchlab/synthetic/local_exits_and_walls.md)
and the [two grids of wall sections](wall_sections.md). Keep the exact
received coordinates, selected atom IDs, radii, probe, center hull and
the $x$ axis fixed within each pair. Use `shared_faces` with
`positive_area`, `min_size=0` and the Python backend. Each step has a
different role.

1. Require a single finite wet component. Verify every full-dimensional
   tetrahedron, separating axes, exact total volume and the dry component
   inventory. Check dry coverage by recursively bisecting until an
   expanded ball contains all four vertices of each leaf. Reconstruct
   the power partition in every wet tetrahedron and match every local
   region to a DFND witness. Check crossing witnesses and connected
   ownership. This covers the entire accessible part of the hull,
   including multiple regions within one tetrahedron.
2. Match each opening by the index of its original physical witness.
   Replay the seven stations on each graph. Compare reachable openings,
   local exit status, endpoint, destination, all first-event ray records
   and public feature counts to the frozen receipt. Mesh IDs, triangle
   lists and build attribution stay with their own records. Ray lengths
   and first atoms are calculated from the same fixed molecular geometry.
   The DFND test concerns location, access and destination.
3. Integrate the open parts of actual hull triangles on **each mesh**.
   Compare outward bounds separately by opening, shift and band. Compare
   their sum in every band with the hull term from the volume integration.
   Check half-open cuts and omitted zeros. This detects transfers of area between openings even
   when their sum is conserved.
4. Integrate source-atom wall areas and center volumes **once** on the
   checked common domain. Reconcile each atom across the two grids. The
   two groove profiles also have prior uncut receipts. The same physical
   domain admits a single measure because every free position belongs to
   the sole verified parent. Duplicating this integral would add no
   information about a triangulation. Keep the original width limits
   of $10^{-12}$ nm² and $10^{-12}$ nm³.
5. In each positive atom–band pair, take one crossing chord from its
   verified power cell. Its endpoints have opposite power signs.
   Bisection with rational coordinates produces a strictly free point
   and a point of nonpositive power at most $10^{-9}$ nm apart, both
   strictly inside the band. Check the free point against all atoms.
   Locate the **same** point in both graphs and require its parent and
   reachable openings. Keep the tetrahedra containing both endpoints.
   By convexity they contain the intervening limiting center. The probe
   at the limit touches the named atom. The free endpoint still has a
   gap. The bracket width is a numerical target for this experiment,
   with no implication for the precision of the PDB.

One chord witnesses contact somewhere in a positive section. It does
not sample wall area uniformly or enumerate its disconnected pieces.
Fractions of changed carriers or missed vertices count observations.
They cannot estimate an area fraction or probability of encounter.
The support test for an entire component instead uses **all** positive
atoms and **all** wet tetrahedra. It detects a missing atom even if its
patch would rarely be sampled.

## Decisions and ownership

Keep the default SciPy route. Do not infer atomic contacts from a
carrier list. Keep structural support available for graph queries and
expose positive wall area and lower-dimensional limiting contact as
separate roles if the maintainer adopts them. A local escape and a wall
can occur in the same band. These measurements supply no calibrated
boundary between pocket, groove, channel and percolating exposure.

TetraRex was renamed **T-Rux**. File provider proposals and bugs in
[MolI/trux](https://git.uibcdf.org/MolI/trux/issues). Retain the original
name and imports when referring to historical runs. Follow the
[current experimental pathway](trux_receiving_contract.md#working-direction)
for subsequent provider runs. The [response in issue 1](https://git.uibcdf.org/MolI/trux/issues/1)
identifies the published internal source of the earlier symbolic
replay, `2886290`, and the later link implementation, `d3a2ea1`.
No provider dependency, package release, default change or timing
comparison follows from this record. TopoMT retains responsibility for
rational witnesses, probe geometry, opening areas and feature roles.

Two proposals are tracked on the T-Rux issue board.

- [T-Rux #2](https://git.uibcdf.org/MolI/trux/issues/2) asks for
  optional batch location of **every** containing cell and exact zero
  slots. Interpolation can stop at the first containing cell. DFND
  needs every owner at an interface.
- [T-Rux #3](https://git.uibcdf.org/MolI/trux/issues/3) asks whether
  a final shared face lies inside one cospherical Delaunay cell. The
  construction trace can include temporary ties. A common sphere
  alone says nothing about which wet regions communicate.

## Archive and checks

The [compressed record](../evidence/dfnd_mesh_sections_v1.json.gz)
stores the exact model and local observation digests per case, both
section grids in nm units, rational endpoints of the contact brackets,
and the retained mesh inventories. Section keys are shifts in nm,
then signed band numbers. Each anchor row holds shift, band, source
atom, free point and nonpositive point. Carrier lists use the same row
order. Each mesh stores sorted source IDs per tetrahedron in the
received order, wet and flat indices, local node count, bracket owners
and aperture intervals by reference opening, grid and band. The complement
of flat and wet rows gives all full-dimensional dry cells.

The [controls](../../tests/test_mesh_sections.py) exercise an opposing
dry tip, split ownership, changed exit destinations, shifted atom areas
and an exchange of opening areas with the same total. The archive tests
recheck the recorded intervals and memberships. A fresh geometric
replay also verifies the mesh, local regions and anchor locations.

## Replaying the observations

On Ixtlilton in `MolI_dev@3.14`, one idle-priority CPU, the paired
groove runs took 177 and 131 s for 1.4 and 2.2 Å. The regular lattice
reused the wall integration of the interrupted comparison. Its final
SciPy verification took 87 s. The displaced lattice initially reached a
432 s wall-clock limit. Staging the grids separately took 155 and 146 s.
The complete SciPy graph and ownership replay with both grids retained
took 185 s. These are selected study stages, including independent
geometry checks. Peak RSS in those runs stayed below 350 MiB.

The focused run passed 37 tests covering mesh sections, wall sections,
opening bands, local exits, lattice exposure and the report protocol.
The final mesh and report subset passed 12 tests. Repository Ruff,
formatting, bounded mypy on the three Python files and both offline
indexes passed. The archive checks include recovery of each uncut
lattice opening by witness and each atom's area on both grids.
Use the [regular checkpoint](../forgejo_receiving_2026_11_20.md) for
full-suite, platform, package and remote CI qualification.

The baseline requires only the existing TopoMT development environment.
For the lattice controls supply `case` as `pathological_perfect_cube`
or `pathological_jittered_cube` and `radius` as `0.4`.

```python
import topomt as tpm
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery
from devtools.benchlab import mesh_sections
from devtools.benchlab.catalog_topology import PDBS

case, radius = 'pathological_perfect_cube', 0.4
query = DFNDQuery(
    probe_radius=puw.quantity(radius, 'angstroms'),
    connectivity_policy='shared_faces', dry_adjacency='positive_area',
)
baseline = tpm.get_topography(
    str(PDBS[case]), method='dfnd', query=query, min_size=0,
    backend='python', workers=1,
)
record = mesh_sections._compare(case, radius, baseline)
```

**Historical alternative for the groove only.** The method below records
how the experiment was run. The current working direction is to defer
further use while TetraRex develops. Use the [isolated build recipe](tetrarex_mesh_review.md#reproduce-the-snapshot)
with TetraRex commit `d3a2ea11f91469c58c4dd87c29cf0f2a5f9ad766`,
a clean source tree. The source digest was
`12548c866d5437e492e32afcd03974d88885ff96da62229c84fddb66eb8455f9`.
The release extension SHA-256 was
`8a366b4ab26d2b6dae201fb1638b5f37e7b0d55badc3a20d4b577148442c28a4`.
Run one case at a time with one worker, one CPU and single-threaded
numerical libraries. Limit the experimental substitution to the isolated
process. The normal provider metadata cannot describe this substitution.
Keep the two provider identities in the experiment and discard the
temporary Topography objects. The `probe_query` helper is in the
[earlier replay](tetrarex_symbolic_replay.md#replay). The two
registered groove radii are 1.4 and 2.2 Å.

```python
from devtools.benchlab import mesh_sections
from devtools.benchlab.local_exit_reference import GROOVE

case, radius = GROOVE, 2.2
left = probe_query(case, radius, 'scipy')
right = probe_query(case, radius, 'xyz')
record = mesh_sections._compare(case, radius, left, right)
```
