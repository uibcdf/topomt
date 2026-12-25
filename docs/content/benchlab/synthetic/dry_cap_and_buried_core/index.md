# Dry cap and buried core

Can a dry graph distinguish a specified exposed protrusion from a
buried cell when both lie in the same dry bank? This control uses a
solid cube of atomic centers and adds one site above the top face.

## Construct the pair

Use eight sites at $(\pm1,\pm1,\pm1)$ nm. Place four interior sites
at the corresponding corners scaled by $1/8$, retaining the corners
with positive coordinate product. The raised variant adds
$(0,0,3/2)$ nm. Every site has radius 2 nm, and the probe radius is
$1/8$ nm. These synthetic radii make full coverage easy to verify.
The expanded sphere of one interior site strictly contains every
vertex. Convexity then proves coverage of the entire center hull.

Use the top of the unraised cube, $z=1$ nm, as the reference plane
for both models. The raised part is a square pyramid with base area
4 nm² and height $1/2$ nm, so its volume is $2/3$ nm³. The small
interior tetrahedron has volume $1/192$ nm³.

## Check the native support

| Observable | Unraised | Raised |
| --- | ---: | ---: |
| Dry tetrahedra | 25 | 31 |
| Dry links through shared faces of positive area | 44 | 55 |
| Dry volume above the reference plane in nm³ | 0 | $2/3$ |
| Exposed triangles incident to the added tip | 0 | 4 |
| Projected exposed footprint in nm² | 0 | 4 |

Clip the captured DFND carriers exactly at the reference plane.
Read their positive-area contacts from the structural inventory
and compare its full set of dry–dry pairs with the dry graph.
The interior tetrahedron has four dry face neighbors and zero
hull faces in both captures. Its volume stays $1/192$ nm³.

This control qualifies dry support and relief for a **supplied**
reference plane. Automatic selection of the plane and registration
of a `Convexity` have their own acceptance checks. The volume here
is defined inside the atomic-center hull.

The [folded reference follow-up](folded_reference.md) recovers the
two reference facets from the same raised capture and checks its
localized dry extent. The [multisite control](multisite_relief.md)
follows a connected group that includes a coplanar atom. The
[competing extents](competing_relief.md) check which parts of that
cap the individual tip hypotheses share or leave unassigned.
The [local dry cap](local_dry_relief.md) tests a relief whose carriers
share faces with wet cells and repeats the measurement with an accessible cap.
The [directional search](directional_relief.md) compares the flat
and competing roofs with two salients separated by a ridge.

```{toctree}
:hidden:

folded_reference
multisite_relief
competing_relief
local_dry_relief
directional_relief
```

## Reproduce the study

Run in the TopoMT development environment with SciPy/Qhull and one
strict Python worker.

```bash
python -m devtools.benchlab.dry_relief_control /tmp/dry_relief.json.gz
```

Download the {download}`dry relief observation receipt <observations_v1.json.gz>`.
