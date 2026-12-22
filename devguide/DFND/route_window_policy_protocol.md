# Choose a transverse window and name its physical terminal sides

21 December 2026 · Base `01a648e8` · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180)

At an independently declared station on a route, take a plane normal
supplied with the station. Compare centered slabs of **0.30 nm** full
thickness (the previous axial survey), **2 probe radii** (one probe
diameter) and **4 probe radii** (the wider sensitivity check). Read the
probe radius from the received exact model. For this first panel use
the Cartesian unit axes and keep the station and normal fixed across
all windows. Record requested caps and any truncation by the original
atomic-center hull. The diameter is the primary reporting scale for the
probe-specific comparison. Publish the fixed and wider controls whenever
their outcome differs. Qualify a statement only at its measured scale.

For a through-route, declare two disjoint sets of whole physical hull
facets independently of clearance and opening IDs. The panel with
axis-aligned ends uses the original two hull support planes normal to the
selected axis. Map those facets to patches in each captured DFN from the
source atom triangles. Verify a distinct route endpoint in each declared
side with positive clearance. A valid through-route gives finite passage.
For an explicitly nonterminal surface experiment, all original hull
facets are lateral. Virtual slab caps are used for checking the window
and carry no terminal role. Keep original opening and patch IDs even when
multiple physical roles belong to the same opening.

Read free vertices on the original hull in the connected piece that
contains the station. A hull piece of a clipped power cell with a strictly
free point reaches a free vertex in that same hull piece by radial
projection. Check physical role by exact hull planes and patch ownership
at those witnesses. A witness incident to both a terminal and a lateral
facet is ambiguous by itself. At least one unambiguous lateral witness
establishes lateral access. Terminal-only access requires owned terminal
witnesses and no lateral or ambiguous witness. With no free hull vertex,
report no hull access. Report unresolved when ownership or mixed roles
leave the result undecided. Preserve a boundary witness for each original
opening and role. The role rule operates on whole facets. A caller-supplied
boundary that cuts through an original facet needs additional evidence.

Use the dense tube's middle station and independently covered band, and
the groove's middle station and verified upward strip. Include the
four-arm crossing at `x=0.04 nm` along west–east, with its original narrow
and wide cases retained as scale controls. In the complete cubic lattice
read the tangent probe at the middle of the positive lane. Include the
small-probe complete lattice along the same lane near one physical end
and compare both end planes. Verify that the route's two terminal sides
can lie in the same opening as a lateral exit. Verify the exact role of
an edge point on a terminal and a lateral plane separately.

Reserve a rectangular variant of the full lattice for transfer. Record
the new input and an independent barrier and path derivation before
running DFND on that variant. Freeze the window and terminal rules in
this file before applying either to the transfer. Separate physical
access, catalogue identity and work cost. Keep every undecided or
scale-dependent observation at its own scope. This study supplies
stations and terminal geometry. Automatic route and interval selection,
body reach and name assignment belong to later stages.

Check the same models through the Python and Rust strict routes with one
worker, a bounded budget and original wet, dry and public identity
controls. If an independent reference disagrees, preserve the reproducer
and discuss it before changing DFND.
