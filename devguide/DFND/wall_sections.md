# Where does a probe meet the wall along a passage?

**15 December 2026 · [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180).**
A probe of radius 1.4 Å encounters **more** wall in the middle of the
surface groove than in the same length of the narrow tube. The groove
also exposes a continuous route upward. The tube has openings only at
the ends. Wall area measures how much boundary there is. Establishing
lateral confinement also requires knowing where a center can escape.

## The middle 9 Å

Use the [fixed bands](../../docs/content/benchlab/synthetic/surface_groove/shape_protocol.md)
on the construction axis, $x$ for `surface_groove` and $z$ for
`straight_tube_narrow_dense`. Combine the three bands centered at
$-3,0,3$ Å, spanning $[-4.5,4.5)$ Å. Use the **limiting center** to
select the band even if its point of contact on an atom lies in another
band. Count an atom once in the combined support if it has positive
wall area anywhere in that support.

| System | Probe (Å) | Atoms | Center volume (Å³) | Center wall (Å²) | Atomic contact (Å²) | Free hull (Å²) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Groove | 1.4 | 24 | 103.488312 | 99.129385 | 32.566450 | 64.512002 |
| Groove | 2.2 | 16 | 42.662645 | 58.101390 | 12.336214 | 33.788241 |
| Tube | 1.2 | 43 | 7.095494 | 31.389187 | 11.694841 | 0 |
| Tube | 1.4 | 40 | 2.194762 | 17.561694 | 5.769450 | 0 |

At 1.4 Å each of the three groove bands has 12 atoms with wall,
33.043128 Å² of center wall and 21.504001 Å² of free hull. The tube
has 16, 22 and 17 atoms with wall in successive bands, with center areas
5.922052, 6.100579 and 5.539063 Å². A single atom can face adjacent
bands. Adding those three counts would give 55 instead of 40.
The tube's five central bands have zero free hull area at both probes.
This agrees with the [independent paths and lateral barrier](../../docs/content/benchlab/synthetic/local_exits_and_walls.md)
on their stated supports. This comparison uses fixed slabs through the
whole hull. It does not measure a radial profile around a fitted axis.

**A local zero deserves care.** At 2.2 Å the groove band
$[-13.5,-10.5)$ Å has about 0.000012 Å³ of free center volume, four
atoms contributing 0.002828 Å² of wall and zero free hull area. These
positions still belong to the single open component. A center can leave
the band and reach the opening. A band without an opening cannot by
itself establish a void, a channel or a laterally closed corridor.

## Recovery of the original component

Keep the [original observations](opening_shape.md) and their source
hashes. The [receiver](../../devtools/benchlab/passage_banks.py) verifies
the frozen archive, strict shared-face query, public parent, openings,
witnesses and input identity. Use the actual reader values in nm.
In the tube the radius of each atom is one binary step above the
original reference value. The two models retain separate identities.
The receiving check verifies a through path on both.

Repeat with centers of the 3 Å bands displaced by +1.5 Å. Both grids
cover the whole hull. Each pair in the third column counts an atom in
one band with a positive patch. A single pair may contain several
pieces. Moving the cuts changes this count even when the atom set and
its area stay fixed.

| System | Probe (Å) | Atom–band pairs, original / shifted | Distinct atoms | Center volume (Å³) | Center wall (Å²) | Atomic contact (Å²) | Free hull (Å²) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Groove | 1.4 | 100 / 100 | 60 | 240.450382 | 251.682346 | 82.683864 | 148.614759 |
| Groove | 2.2 | 68 / 70 | 40 | 92.092250 | 134.615874 | 28.581936 | 71.611956 |
| Tube | 1.2 | 131 / 143 | 81 | 15.369802 | 68.838384 | 25.647494 | 1.520216 |
| Tube | 1.4 | 118 / 127 | 73 | 4.667332 | 37.997638 | 12.483162 | 0.458544 |

For each grid require interval overlap with the uncut center volume,
the uncut wall **of each source atom**, both overall boundary areas and
the free hull **in each band** summed over the original openings.
The earlier opening bands come from planar hull triangles. This replay
recovers the same areas on the boundary of cut three-dimensional cells.
The checks use unrounded values. Tables show representative values to
six decimal places. They describe available centers and limiting contact.
The volume swept out by the body inside dry cells requires a
[separate union calculation](sweep_refinement.md).

## Why the patch test works here

The [developer calculation](../../devtools/benchlab/wall_sections.py)
requires a positive probe, distinct sites with positive radii and one
finite wet component. Preserve every atom, including those outside the
wet tetrahedra. Propose power cells by clipping with the native integer
geometry. Reconstruct the vertices from supporting planes, check omitted
inequalities and submit the complete cell, edge and availability records
to the [reference checker](../../devtools/reference_validator/verify/power_cells.py).
Require one component and agreement on the number of physical openings
before any cut. Multiple parents would require a separate ownership proof.

On atom $i$'s power cell the minimum power is
$\pi_i(x)=\|x-a_i\|^2-(R_i+p)^2$. A cell without a strictly positive
vertex has no free center by convexity. Clip each cell against each
intersected slab and check that all pieces together recover the exact
hull volume. On positive-volume pieces of potentially free cells, rebuild
the section vertices from the verified inequalities and the two cuts.

* A spherical patch has positive area precisely when the section contains
  both strict signs of $\pi_i$. The [section test](limiting_contacts.md#dimension-without-an-area-cutoff)
  constructs a chord crossing in the interior. The positive side belongs
  to the unique finite component, even if the slab alone is disconnected.
  Conversely, ties with distinct sites and intersections with planar
  boundaries lie on circles or points, so a positive patch must cross a
  cell interior. Zero area leaves isolated or curve contact undecided.
* Compute volume by signed triangle flux. In the [wall identity](opening_shape.md#measuring-the-curved-boundary)
  include both slab cuts as planar faces. Count only original hull planes
  toward the free hull. A coplanar exterior face belongs to the band
  beginning at the cut, even when its free volume is zero. Other shared
  cut edges have zero area.
* Require positive lower area for every proved patch and reject a positive
  lower bound without a patch. Apply $(R_i/(R_i+p))^2$ to each center area
  before summing physical contact. Use outward bounds with width at most
  $10^{-12}$ nm² for band areas and $10^{-12}$ nm³ for band volumes.
  An unresolved calculation stops the replay.

The checker verifies the proposed topology with all obstacles. The two
integrations share flux and disk primitives. The [analytic tests](../../tests/test_wall_sections.py)
supply additional controls. On a cube with vertices at $(\pm2,\pm2,\pm2)$
nm and unit expanded radii, each corner contributes a quarter spherical
belt of area $\pi h/2$ in nm² for axial overlap $h$ in nm. Another cube
puts an exterior face on a cut, where its free area is $9-\pi$ nm².
Mixed radii check the physical scaling. The opposite dry tip contributes
a patch at $19/8$ and just an isolated contact at $5/2$ in the
[five-atom units](limiting_contacts.md#the-opposite-dry-tip).

## Reproduction and cost

Run `python -m pytest -q tests/test_wall_sections.py` for the controls.
For a passage use one process, one CPU and the Python backend. Select
one of `(GROOVE, 1.4)`, `(GROOVE, 2.2)`, `(TUBE, 1.2)` or `(TUBE, 1.4)`.

```python
from devtools.benchlab.passage_banks import GROOVE, TUBE
from devtools.benchlab.wall_sections import _passage, _sum

def report(rows):
    sites = set().union(*(r['patches'] for r in rows))
    pairs = sum(len(r['patches']) for r in rows)
    fields = ('volume', 'wall', 'contact', 'hull')
    values = [_sum(r[k] for r in rows).lower for k in fields]
    print(len(sites), pairs, *(round(float(x * s), 6)
          for x, s in zip(values, (1000, 100, 100, 100))))

for shift, rows in _passage(GROOVE, 1.4).items():
    print('shift in nm', shift)
    report(list(rows.values()))
    if not shift:
        report([rows[i] for i in (-1, 0, 1)])
    for i, row in rows.items():
        if row['volume'].upper or row['hull'].upper:
            print(i, sorted(row['patches']))
            report([row])
```

On Ixtlilton with `MolI_dev@3.14`, each run included receiving and both
grids. Wall times below exclude interpreter startup. Peak resident memory
covers the process. Machine load varied between runs. These are planning
observations for the developer checker.

| System | Probe (Å) | Wall time (s) | Peak RSS (KiB) |
| --- | ---: | ---: | ---: |
| Groove | 1.4 | 92.62 | 301680 |
| Groove | 2.2 | 64.46 | 300796 |
| Tube | 1.2 | 247.46 | 300760 |
| Tube | 1.4 | 231.15 | 300780 |

The 122 selected tests passed in 113.80 s on one CPU with a peak RSS
of 354736 KiB. They cover section controls, wall and opening integrals,
contact, reach, sweep, selected public and attribution paths, and
reporting. Ruff, focused mypy, guide indexes and offline comparative
checks passed. Full-suite, installed-build, backend matrix and remote CI
checks remain for a validation checkpoint.

This study leaves `Topography`, the native engine, query defaults and
catalogue unchanged. Public atom roles and the evidence required for
confinement remain under review in the [strict contract](strict_contact_contract.md).
