# Can a route section meet a physical opening?

**16 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180)**

Keep the 87 [original station and orientation pairs](route_escape_protocol.md),
the selected parent, physical opening IDs and route endpoints. Test the
extra [offset fork](../evidence/dfnd_section_openings_v1/offset_fork.json)
below separately. Freeze predictions before inspecting its output.
Use only exact inputs to the strict positive-clearance query.

## Prediction on a fresh branch

On a 2.5 Å cubic lattice remove the west to east axis. A straight arm
runs south from $x=2.5$ Å. A second arm runs north from $x=-2.5$ Å,
turns east at $y=5$ Å and north again to leave at $x=2.5$ Å. Keep the
original expanded radius of 2.1875 Å. Occupied voxels are covered all
the way to their corners. The vacancy lines clear the spheres. Expect
one component, four distinct openings and a clear axial path.

Use the west to east path with normal along x. In the main passage
at $y=z=0$ include $x=-2.5,0$ Å and $x=2.5$ Å plus offsets
$0,\pm0.20,\pm0.3125,\pm0.32,\pm0.40$ Å. For each of these last nine
sections also test the parallel route at $z=0.20$ Å.

- At the first junction and the origin expect no opening in the plane.
  At the second junction both side openings meet the plane. The north
  exit is separated from the main route by the occupied row at $y=2.5$ Å.
- Expect the same separation for the two offset series through 0.32 Å.
  At 0.3125 Å the center ray touches the first obstacle along the south
  arm. At 0.32 Å it penetrates the obstacle. For both offsets a vertical
  step of 0.20 Å should still allow passage south. At 0.40 Å even the
  free parts of the side openings should miss the plane.
- Test these predictions independently with the 3D power-cell checker,
  every connected piece of each planar cut and both axial paths. Keep
  the original distinction between physical openings and terminal roles.

## Comparisons

1. Project the vertices of the carrying hull triangles of each opening
   onto the section normal. Reject strictly disjoint ranges only. Retain
   ties. Never use the patch witness as the extent of an opening.
2. Test the free part of the actual patches in the plane. Intersect the
   planar power triangles with it and test the extreme points against
   the owning ball. Keep one point of greatest positive squared power
   per opening, breaking ties by lexicographically largest position.
   A zero maximum permits no strict crossing.
3. Compare four transverse rays followed by the existing one-turn
   search on empty trials with the same search after each filter. Count
   actual crossing identities and include terminal rays. Also test a
   single straight segment to each selected point. Never infer that
   the station can reach a patch merely because the section meets it.
4. Preserve a distinction between absent, reached and unresolved for
   every station and opening. Require every reference access to survive
   both filters. Validate the stronger intersection test against **all**
   pieces in the section, including those disconnected from the station.
   Check witnesses against the original steric model and their physical
   opening. Report access to other arms separately from terminal access.

On one low-priority CPU measure end-to-end additional work on a received
strict DFN. Charge each alternative for its own setup, station searches
and lookup of distinct successful endpoints. Use the same route inputs
and terminal map throughout. Separate preparation of controls, independent
verification and optional extra checks from the timed comparison. Keep
the native algorithm and topographic feature catalogue unchanged.
