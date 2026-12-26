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

## Which chamber presents more of the middle ring?

Mark atoms 4–7 as the ring and every other atom as an end or a buried
site. Use the [same labels on each chamber](../../../user/reading_topography.md#what-fraction-of-the-wall-do-these-atoms-present).
Each chamber has four ring atoms among eight lining atoms. Their shares
depend on the surface being measured.

| Chamber | Ring area on the center wall | Share of center wall | Share of atomic contact area |
| --- | ---: | ---: | ---: |
| Original, either side | 10.89 Å² | 44.36% | 49.18% |
| With buried sites, either side | 10.89 Å² | 44.36% | 49.18% |
| Shifted ring, left | 12.48 Å² | 43.95% | 48.77% |
| Shifted ring, right | 9.55 Å² | 45.09% | 49.92% |

The shifted ring presents more area on the left. It accounts for a
larger fraction of the smaller wall on the right. Now withhold atom 4's
label on the left. Known labels cover 89.01% of the wall. The ring makes
up 37.03% of the known area and could cover between 32.96% and 43.95%
of the whole wall. These are synthetic positional labels. The
[composition calculation](../../../dfnd/measurements.md#wall-composition)
also accepts labels obtained separately from molecular chemistry.

## Same area, different connectivity

In either original chamber the pairs (4, 5) and (4, 7) each account for
5.44 Å² at a probe radius of 2.15 Å. The neighboring pair has one
connected patch. The diagonal pair has two. The [executable example](../../../user/reading_topography.md#do-the-atoms-form-one-patch)
checks the selected surface with all the other atoms still present.

## A sphere placed in one chamber

Put a sphere of radius 1 Å at $(-3.125,0,0)$ Å in the original tube.
At a 5.8 Å center cutoff, the left chamber has four contacts (0–3)
and the right has none. The whole channel's resident tetrahedra fill
the box. Subtract the eight corner octants and four middle quarter-balls,
then add back the eight quarter-lenses counted twice. The resulting
372.49 Å³ of empty space contains the entire 4.19 Å³ sphere. Its
[occupancy](../../../user/reading_topography.md#what-does-a-separate-pose-occupy)
is 1.12% of the channel, 2.25% of the left chamber and zero on the right.

## How the cut and the mesh affect occupancy

Now [center the same sphere on the throat](../../../user/reading_topography.md#how-does-a-pose-divide-between-chambers).
Each side receives half its volume, 2.0944 Å³. The reference volume
on each side is the empty space in the channel's resident tetrahedra
clipped at the cut. The probe radius stays at 2.15 Å.

| Tube | Left empty (Å³) | Right empty (Å³) | Left filled | Right filled |
| --- | ---: | ---: | ---: | ---: |
| Original | 186.25 | 186.25 | 1.125% | 1.125% |
| Ring shifted by 0.3125 Å | 202.61 | 170.64 | 1.034% | 1.227% |
| With buried sites | 153.00 | 153.00 | 1.369% | 1.369% |

The shift makes the same half-sphere fill a larger share on the right.
For either unburied tube, each half-box loses half the volume of each
of the two sizes of atom and regains one lens at the local ring spacing.

The buried sites present a different effect. They leave the physical
wall and the 372.49 Å³ of empty space in the **box** unchanged. The
mesh now has 13 resident and 28 dry tetrahedra of positive volume.
Five resident tetrahedra cross the cut. Integrating all 41 cells in
the two half-boxes places 66.50 Å³ of empty space in dry tetrahedra
where the probe center cannot reside. This leaves 305.99 Å³ in the
resident set. The increased fraction reflects a smaller denominator.
For a comparison between poses, keep the reference mesh and cut fixed.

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
