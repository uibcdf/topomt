# Which atoms line each chamber?

A probe of radius 2.15 Å can pass between the two chambers. Stop at the
throat and examine the atoms facing each room. Can a change of Delaunay
tetrahedra change the answer even if the space available to the probe
stays the same?

## Four atoms change the mesh

Start from the [twelve atoms](index.md) and then add the
[four buried sites](core_fields.md). Each new ball lies strictly inside
one of the middle balls. Expanding all the balls by the probe radius
preserves this inclusion. The buried sites cannot touch the probe.

The table gives zero-based source indices from
[`get_feature_atom_contacts`](../../../user/reading_topography.md#which-atoms-line-each-chamber).
An atom supporting a chamber is a vertex of a tetrahedron containing
some of its free volume. An atom lining it contributes positive wall
area. The third selection includes every atom the probe can touch in
the limit.

| Mesh and chamber | Support | Lining | Contactable |
| --- | --- | --- | --- |
| Original, left | 0–7 | 0–7 | 0–7 |
| Original, right | 4–11 | 4–11 | 4–11 |
| Buried sites, left | 0–3, 12–15 | 0–7 | 0–7 |
| Buried sites, right | 8–15 | 4–11 | 4–11 |

On the second mesh, a single wet region straddles the throat.
Each chamber keeps its own portion. The four buried sites support
both chambers and the middle ring **4–7** lines both. Every contact
here has positive area. [Point and curve controls](../separated_gates/local_atom_ownership.md#check-contacts-with-zero-wall-area)
show when the last two columns differ.

## Move the throat

Keep the end rings fixed. Move the four central atoms of the original
model to $x=1/32$ nm, or 0.3125 Å. A rule assigning half of each
middle atom to each chamber would now give the wrong answer. For
example, the left and right portions of the probe-center wall on
atom 4 measure 3.11909 and 2.38650 Å².

| Model | Left center wall (Å²) | Right center wall (Å²) | Left atomic surface (Å²) | Right atomic surface (Å²) |
| --- | ---: | ---: | ---: | ---: |
| Original | 24.54371 | 24.54371 | 7.76834 | 7.76834 |
| Buried sites | 24.54371 | 24.54371 | 7.76834 | 7.76834 |
| Shifted middle ring | 28.38733 | 21.17222 | 8.97776 | 6.71081 |

The first area is measured on spheres of radius $R_i+p$, the second
on the actual atoms of radius $R_i$. Each atom has its own area factor
$(R_i/(R_i+p))^2$. The throat plane counts toward neither surface.
These measurements describe a spherical probe. A ligand pose requires
a separate contact analysis.

## Independent check and replay

Divide the known box at the middle ring before computing DFND. The
reference validator reconstructs the power cells, checks connectivity
inside each box and tests limiting contacts with all obstacles. Each
side contains one connected free region. A separate triangle flux
calculation bounds the wall per atom. All six chamber measurements
agree with the reference contact dimensions and area intervals.
The test requires interval overlap and widths at most $10^{-12}$ nm².

Replay with SciPy/Qhull, strict shared-face connectivity, positive-area
dry adjacency and one Python worker.

```bash
python -m devtools.benchlab.chamber_atom_roles /tmp/chamber_atom_roles_v1.json.gz
```

The {download}`six chamber records <chamber_atom_roles_v1.json.gz>` retain
input and certificate hashes, source indices, support keys and area bounds.
