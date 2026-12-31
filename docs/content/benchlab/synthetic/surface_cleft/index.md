# Does a deep indentation make a cleft?

The file is called `surface_cleft`. Its construction removes sites
inside a **circular cone**. A deep axis is expected. The question is
whether the retained atoms also form two long flanks with a narrow
gap between them.

Download the {download}`1,583-site system <../../../../../topomt/data/synthetic/surface_cleft.pdb>`.
The sites lie on a 2.2 Å lattice. Each argon sphere has radius
1.88 Å. The nominal cut narrows from 9 to 2 Å over 16 Å.
Measure the space left for the **center** of a 1.4 Å probe in
the actual PDB.

## Compare three depressions

Follow the line x = y = 0 from the upper hull towards decreasing z
until the first contact. At half of this distance, measure the span
between the first obstructions in opposite directions along each axis.

| System | Axial depth (Å) | x span (Å) | y span (Å) |
| --- | ---: | ---: | ---: |
| [Surface groove](../surface_groove/index.md) | 3.04054 | 21.49771 | 3.49771 |
| [Funnel](../surface_funnel/index.md) | 7.12000 | 4.71887 | 4.71887 |
| Deeper cone | 12.32914 | 6.74747 | 6.74747 |

In the deeper cone, start at z = 17.6 Å. Sites 764 and 938 tie
at the first axial contact, using zero-based PDB order. At a quarter
of the depth both widths are 9.28940 Å. At three quarters they are
3.31370 Å. The construction is symmetric under exchange of x and y.
Those two directions leave oblique directions and the shape between
sections open. The groove has a long direction that can also be
followed [along the trench](../surface_groove/opening_shape.md).
A pair of opposing wall contacts by itself would describe all three
examples.

## What does Topography report?

At this radius DFND connects 56 local regions. Topography registers
one `Pocket` and one `Mouth`. The other two systems have the same
public families. Independently, a search for interior maxima of
clearance rules out trapping anywhere in each of the three center
hulls for probes of radius 1.4 Å or larger. A sufficiently large
probe can lose all fit. A deep position and a trapped position are
different observations.

The following query asks which atoms can actually touch the probe.
Run it beside the downloaded PDB. The wall calculation checks atoms
throughout the system and can take longer than detection.

```python
import topomt as tpm

q = tpm.pyunitwizard.quantity
topo = tpm.get_topography(
    'surface_cleft.pdb', method='dfnd', probe_radius=q(1.4, 'angstroms'),
    connectivity_policy='shared_faces', min_size=0, workers=1,
)
roles = topo.get_feature_atom_contacts('POC-1')
support = set(roles['support_atom_indices'])
wall = set(roles['wall_atom_indices'])
contacts = set(roles['contactable_atom_indices'])
print(len(support), len(wall), len(contacts - support))
```

```text
36 105 69
```

All 105 wall atoms are contactable here. Selecting only tetrahedron
vertices would omit 69 of them. For a molecular wall that choice could
change which residues enter a later chemical analysis.

## Is the solid wall connected?

Compare dry tetrahedra in the same queries. The default `face`
rule connects a pair across a triangle with the same three atoms.
Two adjacent patches of a lattice may use opposite diagonals on
the same square. The `positive_area` rule also connects tetrahedra
that share part of a face with positive area.

| System | Dry tetrahedra | Groups by face | Extra pairs by area | Groups by area |
| --- | ---: | ---: | ---: | ---: |
| [Groove](../surface_groove/passage_banks.md) | 675 | 9 | 395 | 1 |
| [Funnel](../surface_funnel/index.md) | 2,149 | 19 | 1,588 | 1 |
| Deeper cone | 7,146 | 24 | 5,265 | 1 |
| [Displaced well](../pathological_pocket_in_pocket/index.md) | 2,748 | 1 | 0 | 1 |

Every extra pair shares a polygon of verified positive area. Some
pairs already belonged to the same group. The groove has 164 extra
pairs **between** groups among the 395 overall. In all four tests the
two policies agree on the probe's regions and opening. The dry graph
describes whole tetrahedra where the center cannot fit. Parts of wet
tetrahedra can also exclude the center.

The {download}`measurement record <reference_v1.json>` includes all
contacts, interval endpoints and graph identifiers. Independent
checks cover the specified sections and escape. The total volume
and global number of connected regions still need their own reference.
