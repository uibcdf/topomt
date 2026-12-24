# Which atoms line a particular part of a pocket?

At a probe radius of 1.4 Å, follow an admitted deep span of the
[stepped floor](parent_shape_observations.md) and the reachable
station in the [partly covered groove](../partly_covered_groove/index.md).
Each lies in a captured `Pocket`. Take a small box around each
observation and ask which source atoms supply the mesh, bound the
space for the probe center, or can be touched from that space.

| Observation | Box bounds by axis in Å |
| --- | --- |
| Deep span of the stepped floor | x [4.375, 8.125], y [−5, 5], z [5, 15.625] |
| Station in the covered groove | x [−9.375, −6.875], y [−3.75, 2.5], z [0.625, 5.625] |

The first box follows part of the admitted straight span. The second
contains the exact start of the checked detour to the pocket's mouth.
Read each route through its captured parent. The boxes specify the
positions of the **probe center**. A physical contact point is on the
original atomic sphere and may lie outside the box.

## Assign the three roles

Intersect the box with the original Delaunay mesh. A carrier contributes
its four **support atoms** when it contains a positive-volume piece
of the parent's free space inside the box.

Clip the all-atom power cells to the same box. Verify coverage and
the power owner at the clipped vertices using exact arithmetic.
An atom supplies **wall** where its expanded sphere contributes a
patch of positive area accessible from strictly free points. Point,
curve and patch contacts all qualify as **contactable**. The receipts
keep a rational approach witness and either an exact limiting point
or a chord whose single crossing identifies a representative contact.
The witnesses are checked against the original atom balls expanded
by the probe. Clipping planes set the measurement bounds and supply
no atomic wall.

## What changes with the source order?

| Observation | Carrier tetrahedra, original → reversed | Support atoms, original → reversed | Wall atoms in each order | Contactable atoms in each order |
| --- | ---: | ---: | ---: | ---: |
| Deep span of the stepped floor | 38 → 40 | 25 → 26 | 33 | 33 |
| Station in the covered groove | 11 → 9 | 12 → 10 | 6 | 6 |

The physical roles agree by source atom ID. In the original
stepped-floor mesh, eight wall atoms are outside the local carrier
union. In the original roofed mesh, six atoms in that union have
no contact within the box. Source indices 245 and 246 are added roof
atoms and both contribute positive-area wall. Every observed contact
in these two boxes is a patch. A separate analytic box control also
checks an isolated tangent that contributes no wall area.

Each capture retains its own parent and mesh identity. A trusted local
snapshot preserves its box, source IDs and witnesses when read with
picometres as the working length unit. All physical measurements
in the receipts are stored as rational values in nm.

These measurements apply to the two boxes and this probe radius.
Membership in the parent allows paths through the rest of the
pocket. The experiment makes no claim that each contact can be
reached along a path that stays inside its box. A ligand pose would
require its own geometry and chemistry.

## Reproduce the study

Use SciPy/Qhull and strict DFND with one Python worker in the TopoMT
development environment. Run from the repository root.

```bash
python -m devtools.benchlab.local_atom_roles stepped_floor /tmp/stepped_roles.json.gz
python -m devtools.benchlab.local_atom_roles covered_groove /tmp/covered_roles.json.gz
```

Download the {download}`stepped-floor receipt <local_atom_roles_stepped_floor_v1.json.gz>`
and the {download}`covered-groove receipt <local_atom_roles_covered_groove_v1.json.gz>`.
