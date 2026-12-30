# How much of the pocket do the two runs describe?

The [two shape observations](index.md#what-do-the-two-arms-look-like)
come from the same open pocket at a probe radius of 1.25 Å. The
three direction windows agree on where the supported runs start
and end along the course. To compare their spatial reach, carry
each pair of endpoints across the pocket in two planes. The
cleft-like run defines a band along $x$. The groove-like run
defines a band along $y$.

```{figure} coverage.png
:alt: The accessible opening of the bent trench with dotted planes delimiting two bands. The colored regions show the cleft band, the groove band, their overlap and the area outside both. Two bars compare the opening area and the volume in those four regions.

Left, the accessible opening as seen from above. Right, shares
of its area and of the volume accessible to the probe center.
The bars use midpoints of the independent measure bounds.
```

## Some space belongs to both bands and some to neither

Count the common part once. Use the entire connected parent as
the volume denominator and its original opening as the area
denominator. The independent bounds below are in percent,
rounded outward.

| Region | Independent opening area (%) | Independent volume (%) | DFND volume (%) |
| --- | ---: | ---: | ---: |
| Cleft band only | 14.36–14.58 | 14.30–14.56 | 14.43 |
| Groove band only | 56.84–57.54 | 56.13–56.98 | 56.56 |
| Both bands | 6.27–6.43 | 6.54–6.74 | 6.64 |
| Outside both bands | 21.79–22.21 | 22.13–22.62 | 22.38 |

The longer run reaches the larger band, and about 22% of the
parent lies outside both. The overlap includes room where the
longitudinal extrapolations can compete. Neither the overlap nor
the outside has a shape assignment in this comparison.

The figure also shows a small patch in the groove band at the
far end of the **narrow** arm. That sector contributes about
19.17 Å³ to the groove band although the groove measurement
comes from the wide arm. A band can reach space far from the
measurement it projects.
The [connected-section comparison](sections.md) follows the actual
route through the same planes to see which pieces it reaches.

Two rectangular prisms enclose the immediate neighborhoods of
the independently specified strips. All points in the prisms
clear every expanded atomic sphere. Together they account for
about 46% of the free volume. The bands capture more geometric
extent. Their extra space includes wall scallops and
parts that the original transverse measurement never sampled.

## Check the spatial partition on the public parent

Read the measured volume and opening area from the parent and
send the four stations to `Topography.get_feature_joint_partition`.
The captured parent has 2684.74 Å³ of free volume and 336.65 Å²
of opening area. Both totals and all nine sector volumes agree
with the independent bounds. The four cuts leave 28 parts across
eight sectors with free volume. Seven sectors meet the original
mouth. The registry and the wet and dry graphs agree with the
capture from which the two observations were read.

The independent calculation uses the complete square-grid floor
and all retained columns. For every horizontal tile it encloses
the distances to the floor sites and the occupied columns.
Those bounds give the free length along the vertical line.
At the roof, the calculation bounds the free area of the same
tile. Summing these intervals in each sector gives the full
balance. Using 128 subdivisions per lattice pitch bounds all
reported shares within one percentage point.

## Reproduce the comparison

The {download}`coverage receipt <coverage_v1.json.gz>` contains
the plane coordinates, volumes, opening areas, shared and
unassigned fractions, and the original mouth identity.

```bash
python -m devtools.benchlab.bent_trench_coverage "$out/coverage_v1.json.gz"
python -m devtools.benchlab.plot_bent_trench_coverage "$out/coverage_v1.json.gz" "$out/coverage.png"
```

```{toctree}
:hidden:

sections
```
