# Shelf-to-core access protocol

Use the independently defined [floor-and-roof geometry](../surface_depressions_with_interior_bypass/index.md).
Fill the left missing floor site to make a shelf. Leave the right site
empty to give a core below the surrounding floor. Move the half floors
apart in the detached variant. Fill the right site as well in the flat
control. Preserve the complete atomic-center hull in each case.

Coordinates below are given in lattice units of 0.25 nm. Use spherical
probes of 3/8 and 5/16 lattice units. The pre-entry wall layer has thickness
1/20 nm. Also test the detached control's separator at thickness 3/32 nm,
where a negative conclusion from the plane alone is unavailable.

For each control define three landing centers at `x=-1` and
`y=0,±1/2`. Lift them to the local floor height plus 1/512 lattice units.
Each landing is a square of half-width 1/65536 nm, parallel to the floor
at the lifted height. Check the entire square against all expanded balls
and require one dilated floor ball to cover it. A walker starts at the
declared center of its square. In the detached control use the same
coordinates relative to each shifted bank.

The target for the two pocket controls is the floor depression at
`(x,y)=(1,0)`. Use the lifted position and require that its height is
below one lattice unit while the center of the solid shelf lies above
one unit. The two entrance anchors lie on the supplied cross-section
at `x=3/4` and `y=±1/2`. In the flat control test the same lifted
coordinates of the pocket core as a covered patch. There is no target
at those coordinates.

Measure two supplied pre-entry shelf routes at `y=±1/2`, starting at the
corresponding landing and ending at the entrance. Include the shelf links
from the middle landing to each side landing. Resolve floor paths
as lifted polylines with projected spacing at most 1/32 lattice units.
Every segment must have strict clearance from all atoms. To bound its
maximum wall distance use a floor atom whose dilated ball contains both
endpoints. This suffices for the whole segment by convexity. The
resulting graph is a declared set of verified spatial paths within one
DFN component.

Include an ocean exit from the north landing towards `y=1` and
detachment branches from the middle and south landings, rising to
`z=7/4`. In the pocket controls, follow each entrance to the lowered core
and include a separate exit at `y=±1` on the corresponding side. In the
detached control verify an unrestricted route between the shelf and core
at `z=3/2`. Any route to the entrance must cross `x=0`. Compare the
plane's minimum clearance to the layer thickness using every atom.

Use equal weight per declared path. Stop before entry at detachment
or ocean escape. After entry allow the full free path to the core and
record ocean escape and a return toward the shelf as separate outcomes.
An entrance crossing changes the walk state. Count path transitions.
Report the chance of crossing the entrance, the chance of reaching the
core and the conditional number of transitions. Check the linear solve
against finite propagation. Keep a separate diffusion benchmark on the
reflecting flat strip with length four layer thicknesses. Compare
reflected five-point finite differences on 12, 24 and 48 cells per layer
thickness to the analytic wall-start series at one and two thicknesses.

The walk covers the declared spatial paths and fixed starts. Geometry
elsewhere in the layer, a distribution of surface arrivals and physical
transport times require their own evidence.
