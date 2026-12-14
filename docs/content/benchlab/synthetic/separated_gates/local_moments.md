# Two equal volumes on opposite sides of a gate

How can we tell where the free space lies inside tetrahedron B?
Cut it at $x=0$. The two sides give the probe exactly the same
amount of room by symmetry. But a position on the left contributes
a negative value to the integral of $x$, and its mirror image on
the right contributes a positive one.

```{figure} local_moments.png
:alt: At a probe radius of 1.0 Å the left and right parts of node 0 connect above the central atoms. At 1.4 Å a barrier separates node 0 on the left from node 1 on the right.

A section of B at $y=0$. The colored areas show allowed probe centers
on either side of the dotted measuring plane. Gray indicates excluded
positions. The narrow passage near the top of the first panel closes
in the second. Each panel uses the node IDs of its own strict DFN.
```

[Inspect the calculation and the paired tubes](inspect_local_moments.ipynb).
For a local replay, save the {download}`notebook <inspect_local_moments.ipynb>`
and all three tables in the same directory.

- {download}`Six-carbon gates <moments_separated_gates_v1.json.gz>`
- {download}`Four-ring tube, narrow interval <../two_chamber_tube/moments_narrow_interval_v1.json.gz>`
- {download}`Four-ring tube, throat first <../two_chamber_tube/moments_throat_first_v1.json.gz>`

## What the sign tells us

Each allowed position contributes a volume element $dV$. Weight
that element by $x$ to get its contribution to the first moment
$m_x$. Weight it by $xz$ to get its contribution to the mixed
second moment $Q_{xz}$. Inside B, $z$ is positive, so both integrals
change sign across the plane. All entries below use the original
coordinate origin and the **three-dimensional** volume of each piece.

| Probe (Å) | Side of B | Wet node | Volume (Å³) | $m_x$ (Å⁴) | $Q_{xz}$ (Å⁵) |
| ---: | --- | ---: | ---: | ---: | ---: |
| 1.0 | Left | 0 | 4.405425 | −13.769337 | −17.591881 |
| 1.0 | Right | 0 | 4.405425 | +13.769337 | +17.591881 |
| 1.4 | Left | 0 | 3.100201 | −10.532045 | −13.646057 |
| 1.4 | Right | 1 | 3.100201 | +10.532045 | +13.646057 |

At 1.0 Å both rows describe parts of **one** wet node. At 1.4 Å
the two parts have distinct owners. In both cases, adding the rows
cancels the signed moments shown. A zero first moment is compatible
with a passage and with two disconnected pieces. The
[connectivity study](region_transfer.md) establishes which one
we have and follows each region to its parent.

## Does the answer depend on the triangulation?

The [paired tube study](../two_chamber_tube/throat_volumes.md)
changes the tetrahedra while keeping the same excluded space, hull
and measuring plane. At 2.15 Å the narrow control has 18 wet nodes
on one mesh and 22 on the other. Integrating over the whole tube
gives 28.157632 Å³, $m_x=90.103844$ Å⁴ and $Q_{xx}=541.923790$ Å⁵
on both. These raw moments depend on the origin. Use the same frame
for every piece before adding them.

For the six pairs of tube graphs the bounds agree across meshes for
all ten entries on the left, on the right and in the whole tube.
The notebook also checks the sum of each node's two parts against
its full integral. An independent subdivision into small boxes
provides a coarser check of each physical half. The tighter bounds
come from integrating over clipped power cells. These are measurements
of supplied regions at fixed probe radii. The [shape study](../void_with_island/shape.md)
uses these moments to identify the long principal line of each tube.
Automatic chamber boundaries remain open.

```{toctree}
:hidden:

inspect_local_moments
```
