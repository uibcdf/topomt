# Physical wall and structural shores of a connected slab piece

21 December 2026 · Base `a7e3b3af` · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180)

Evaluate a registered strict wet feature from the same station, normal,
slab limits and probe as the connected-access query. Attribute curved
expanded-sphere area to original source atoms for the selected clipped
piece, and convert each patch to the corresponding area on the original
atom. Preserve outward bounds. The virtual caps and planar hull
contribute only to the closing flux, never to the curved area inventory.

For the structural view take the existing common-subdivision shores.
Clip their polygons to the same slab and retain positive area when the
selected piece occupies the incident wet tetrahedron inside the slab.
Record a free center witnessing that occupancy, the dry tetrahedron and
its original dry component. A shore's full clipped area belongs to the
mesh incidence. It supplies no measured area of probe contact on the
shore. Membership of a wall atom in a bank is a separate source-index
association, potentially shared by several banks. Avoid assigning that
atom's curved area to any bank by membership alone.

| Control | Comparison |
| --- | --- |
| Eight equal spheres on cube corners | A 0.2 nm slab through the upper four spherical belts has four atoms with known quarter-belt areas and an atomic-to-expanded area ratio of one quarter. |
| Complete lattice at half-width `3/16 nm` | The selected positive-Y, positive-Z lane has four contributing atoms and the [analytic wall area](../../tests/test_lattice_lanes.py). Its no-hull-access result holds independently of the dry inventory. |
| Four-arm crossing | Use both [bounded slabs](connected_section_access_results.md) and the same station at 0.40 Å. Compare per-atom areas against an independent checked box partition. For the narrow slab also clip that reference to the central piece by isolating the arms behind the covered `y=±0.25 nm` planes. Opening the wider support may change the wall atom set. |
| Tube and groove | Use the central 3 Å bands at 1.4 Å from the [earlier wall profiles](wall_sections.md). Compare per-atom areas, shore areas and retained bank membership. Repeat groove with `positive_area` to check the structural grouping on the same geometry. |

Compare the Python and Rust captures and preserve the original graph
and feature registry. Keep the new measurements opt-in. This delivery
covers bounded slabs and positive-area walls. Plane-only curves, body
reach onto shores, the automatic choice of slab and catalogue interpretation
have separate acceptance checks.
