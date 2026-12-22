# Bound the dry volume swept from a route window

21 December 2026 · Base `050b7bda` · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180)

Use the same center piece, probe radius, original hull and dry tetrahedral
partition as the [tube and crossing witnesses](slab_probe_body_results.md).
Only the center is restricted to the connected piece in the slab. The
target domain is every full-dimensional dry tetrahedron of the original
hull, including cells beyond either cap and cells without a parent shore.
Bound the volume of the union of the translated probe balls in that dry
domain. Within each target cell count the covered volume once, across all
eligible source power cells. The dry tetrahedron interiors are disjoint.

Build conservative outer enclosures and strictly free inner samples from
the selected part of each clipped source power cell. Use the existing
exact-offset and outward grid bounds for candidate assignment and volume
integration. Each broad-phase exclusion must follow from a distance
bound. Keep a record for every dry cell, including exact zeros. Preserve
the lower and upper endpoints through the dry sum, and report the
subtotals over targets with and without a shore on the original parent.

Recheck the frozen positive witnesses and their dry sub-tetrahedra in the
received geometry. Keep the larger of the integration and witness lower
bounds for each cell, and fail if any frozen lower bound exceeds its new
upper bound. Verify any recovered positive reach in a target without a
shore using an additional exact placement where a witness is available.
Keep undecided zero-versus-positive cells explicit.

Start with a serial pilot using source depth one, target depth six and
sixteen refinements per case. Use the passage study's width policy for a
bounded follow-up. Increase the target or source budget after measuring
the pilot and report the final bounds, budget and achieved width. If the
width target remains open, report the enclosed union as an interval and
keep the precision and the per-cell reach decisions separate.

On Ixtlilton use the active development environment, one low-priority CPU
and one numerical thread per replay. Verify the original result and mesh
identities and compare the Python and Rust captures. Preserve the frozen
point witnesses, atom selections and graph evidence. Discuss an apparent
scientific disagreement before altering any DFND decision.
