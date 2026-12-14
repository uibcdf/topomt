# How much of the chamber do the cuts share?

In the tighter model, moving two windows changes the chamber
volume from **19.483 to 25.559 Å³**. The probe can still visit the
same places and leave through the same four mouths. Which part
of the chamber stays put?

[Explore each partition in Jupyter](inspect_cut_membership.ipynb).
Save both downloads together for a local run.

{download}`Notebook <inspect_cut_membership.ipynb>` ·
{download}`Volumes, partitions and DFN assignments <cut_membership_v1.json.gz>`

## Move one window at a time

Keep the probe radius at 0.9375 Å and the west and south windows
at 2.5 Å from the center. Choose either 2.5 or 5 Å for each of
the east and north windows. Each choice leaves one connected
chamber and four connected arms. Each arm still leads to its
own mouth. These are the four alternatives from the [construction
audit](fixed_sections.md#how-much-does-the-reference-tell-us).

| First spans included | Chamber (Å³) | East arm (Å³) | North arm (Å³) |
| --- | ---: | ---: | ---: |
| Neither | 19.483 | 5.802 | 5.596 |
| North only, as constructed | 22.789 | 5.802 | 2.290 |
| East only | 22.253 | 3.031 | 5.596 |
| Both | 25.559 | 3.031 | 2.290 |

Read down the first two rows. Moving the north window transfers
3.306 Å³ from that arm to the chamber. The east arm keeps its full
length. Moving just the east window transfers 2.770 Å³ instead.
The west and south arms keep 4.580 and 2.399 Å³ throughout.

Altogether, **19.483 Å³ always belongs to the chamber**, 12.299 Å³
always belongs to the arms and 6.076 Å³ changes hands. All four
assignments account for the same 37.859 Å³ of space accessible
to the probe center inside the hull. Values are rounded separately.

## What if we change which cuts we accept?

```{figure} cut_membership.png
:width: 820px
:alt: In the wider model the first north span stays in the chamber after local tests. In the tighter model the north and east spans can change hands. Adding more stations also affects the west arm and the second east span.

Each rectangle shows one box seen from above. Its number gives
the accessible volume in Å³ throughout that box. The white lines
delimit boxes. The free space inside them can have curved walls.
North points up and east points right.
```

The [local tests](local_windows.md) ask whether each candidate
separates two habitable spans and how the passage narrows
between them. Keep every cut that passes before ranking.
In the wider model both survivors include the first north span
in the chamber. In the tighter model all four choices survive.

| Model | Allowed cuts | Count | Always chamber (Å³) | Changes hands (Å³) | Always arm (Å³) |
| --- | --- | ---: | ---: | ---: | ---: |
| Wider | East and north choices | 4 | 21.060 | 6.895 | 12.299 |
| Wider | After local tests | 2 | 25.185 | 2.770 | 12.299 |
| Wider | All stations | 12 | 21.060 | 10.700 | 8.494 |
| Tighter | East and north choices | 4 | 19.483 | 6.076 | 12.299 |
| Tighter | After local tests | 4 | 19.483 | 6.076 | 12.299 |
| Tighter | All stations | 12 | 19.483 | 9.882 | 8.494 |

The last row for each model restores every station with the
required connections. We can now move the west window to 5 Å
and the east window as far as 7.5 Å. These extra choices put
another 3.805 Å³ in play. The center remains in every chamber
because the innermost planes are still at 2.5 Å.

**The common volume depends on the alternatives we allow.**
In these families one cut attains the intersection of the chamber
interiors and another attains their union. That need not hold
in general. For example, keep just the two middle rows of the
first table. Neither places both spans in the chamber, even though
their union includes both. The archive keeps each complete partition.
Counting how often a span occurs gives no physical probability.

## Does the mesh change these volumes?

The [five meshes](branch_mesh.md) of the tighter model place
19 to 24 wet nodes in the central box. All give **19.482706 Å³**
there. For each of the nine boxes, the five volume intervals and
the independent validator interval share a common value. The
connected groups of nodes also recover the same eight links between
boxes and the four distinct exits.

We checked that every wet tetrahedron fits wholly inside one box.
This matters when a representative point lies on a shared face.
The face still carries a passage but contributes zero volume.
A plane through the interior of a wet tetrahedron would require
a separate calculation of the volume on each side.

The [two-chamber tube](../two_chamber_tube/index.md) provides a
control at 2.1484375 Å. The single prescribed separator at zero
leaves 7.962231 Å³ on each side, each with its own exit. There
is no variable space when we allow only one cut.

## Reproduce the checks

The [protocol](cut_membership_protocol.md) uses full boxes, including
free space beyond the narrow sleeves of the local tests. The
independent validator checked every positive box at an absolute
interval width of at most $10^{-6}$ Å³. For the tighter model
we rebuilt all five Python DFNs and reused the [checked node
volumes and hull](branch_measures.md) after matching the graphs.
The notebook recomputes the assignments and volume checks from
the saved measurements. Run the following in the checkout to
repeat the calculation with one worker.

```sh
python -m devtools.benchlab.cut_membership measured.json.gz
python -m pytest -q tests/test_cut_membership.py
```

```{toctree}
:hidden:

cut_membership_protocol
inspect_cut_membership
```
