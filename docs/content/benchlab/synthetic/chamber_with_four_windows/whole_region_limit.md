# How accurately can whole DFN regions recover this chamber?

At a probe radius of 0.9375 Å, the straight and displaced windows
give different limits on the accuracy of a chamber defined by whole
DFN regions. The [registered calculation](whole_region_limit_protocol.md)
uses the independently checked central box and the same four-mouth
component in each model.

For each region, measuring its accessible volume inside and outside
the box gives two possible errors. Excluding the region misses its
inside volume. Including it adds its outside volume. The sum of the
smaller of those two quantities for every region bounds the best
possible selection from this graph. The minimizing selections in
both controls are connected.

| Window | Frozen inclusive profile error (Å³) | Best whole-region error (Å³) | Error avoidable by choosing different whole regions (Å³) |
| --- | ---: | ---: | ---: |
| Straight | 0 | 0 | 0 |
| Displaced | 0.148340 | 0.026471 | 0.121869 |

The straight chamber is recovered exactly by a connected union of
15 regions. In the displaced case, the best union has 18 regions.
Adding region 4 to the frozen relative-profile selection reaches that
minimum. Region 4 lies completely inside the chamber. The vote assigned
it to the arm. Its inclusion accounts for about **82%** of the original
error.

## Where the remaining error lies

| Region | Central box face crossed | Interior volume (Å³) | Exterior volume (Å³) | Choice at the minimum |
| --- | --- | ---: | ---: | --- |
| 3 | South | 0.013235 | 0.160543 | Exclude |
| 59 | North | 0.576588 | 0.013235 | Include |

Both portions of each region are independently positive. The source
tetrahedra extend beyond just the indicated face, so these two
contributions lie across the south and north boundaries of the box.
Excluding region 3 misses 0.013235 Å³. Including region 59 adds
0.013235 Å³ outside. Three other regions have exterior upper bounds
of $10^{-12}$ Å³ and lower bounds of zero. Their optimal inclusion
is certified from their larger positive interior volumes.

Two other tetrahedra each contain two distinct free regions. All four
vertices of each tetrahedron lie inside the box. An independent
all-atom check on each tetrahedron assigns its two interior volumes
to the corresponding DFN regions. This establishes zero exterior
volume for all four of those regions and reconciles their interior
volumes with the whole-tetrahedron totals.

The positive error bound applies to this fixed spatial reference and
this DFN partition. A better whole-region rule can recover region 4.
Recovering the exact box-defined chamber also requires a way to report
portions of regions 3 and 59. The vote rule and the representation
question remain under [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179).

{download}`Per-region bounds, source atoms and minimizing selections <whole_region_limit_v1.json>`

```{toctree}
:hidden:

whole_region_limit_protocol
```
