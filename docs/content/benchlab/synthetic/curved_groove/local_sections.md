# Depth and opposing walls around a bend

The [shallow groove](index.md) and [deep depression](../deep_bent_depression/index.md)
differ in how many layers are carved beneath the same roof. They
supply a controlled comparison between a shallow furrow and a
deep depression with facing walls. The area of their upper
opening, its distribution and the horizontal course can be held
fixed while entry depth changes.

## Follow the bend in its local frame

The direct chord between the two ends at layer 4 is blocked in
both models. Along the supplied three-segment course, every
point in the 0.9375 Å planar band still has a free vertical exit.
The proof qualifies this complete band, including the two joins.
The deep version permits the same vertical movement starting
three layers lower. The geometric verification uses the original
atom balls.

For the width, start halfway along each segment at layer 4.
Rotate its tangent within the horizontal plane by a quarter turn
and trace rays along the two opposing normals. Both rays hit the
wall at all three stations and both radii. The summed distances
give the local span. Independently trace down from the roof on
the same line in plan to measure the entry depth.

| Probe | Section | Width shared by both | Shallow depth | Deep depth | Shallow depth / width | Deep depth / width |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1.4 Å | First straight | 9.618 Å | 4.809 Å | 16.059 Å | 0.50 | 1.67 |
| 1.4 Å | Diagonal | 6.983 Å | 4.809 Å | 16.059 Å | 0.69 | 2.30 |
| 1.4 Å | Last straight | 8.440 Å | 4.220 Å | 15.470 Å | 0.50 | 1.83 |
| 1.6 Å | First straight | 9.137 Å | 4.568 Å | 15.818 Å | 0.50 | 1.73 |
| 1.6 Å | Diagonal | 6.581 Å | 4.568 Å | 15.818 Å | 0.69 | 2.40 |
| 1.6 Å | Last straight | 8.040 Å | 4.020 Å | 15.270 Å | 0.50 | 1.90 |

These sections describe the sampled stations and their supplied
directions. The width is measured at the common layer, and the
depth follows the vertical line to its first atomic contact. The
ratio is a physical descriptor with an explicit section height.

```{figure} local_sections.svg
:alt: Plan of a bent groove with three measured cross sections, together with six depth-to-width ratios at 1.4 angstroms. The straight endpoint chord crosses solid atoms.

The plan shows the known course, the blocked endpoint chord
and the three wall-to-wall sections. The ratios use the same
width at a given section in both models.
```

### The opening stays the same

The upper opening has area **314.932 Å² at 1.4 Å** and
**292.932 Å² at 1.6 Å** in both models. The two 3 Å area grids
also agree on the distribution in x. These are two cuts of the
same physical roof from a separately constructed rectangular
reference and the DFND boundary faces. The planar integration
primitive is shared.

At both probe sizes, strict DFND reports one `Pocket` and one
`Mouth` in each model. At all three sections, the roof position
and both sampled interior heights reach the same opening.

### Can a deep station trap the probe?

The compatibility classifier gives the shallow groove the
name `Groove` and the deep depression the name `Pocket`.
Its interior-to-gate ratio for the deep model is about 1.038.
The exact check at each of the three low stations gives a
different kind of information. Along each upward path the
smallest clearance equals the clearance at the starting station.
Every probe that fits at one of these three low stations can
therefore leave vertically. The common fit and escape limits are
**2.313 Å** at the first two stations and **1.870 Å** at the third.
The claim concerns these stations.
A whole-feature verdict requires support beyond them.

Depth relative to local width separates the matched models at
all six sections. Their upper exit stays distributed along
the bend in both variants. Keep those observations available
for the physical morphology review. [Current catalogue rules](../../../dfnd/classification.md#morphological-refinement)

See the [follow-up with inferred directions](inferred_frame.md) for
measurements made without supplying the construction course.

## Replay

The [protocol](protocol.md) fixes both lattices, the radius sweep,
the continuous path witnesses and the three local normals.

```bash
python -m devtools.benchlab.curved_depressions observations.json.gz
python -m devtools.benchlab.plot_curved_depressions observations.json.gz local_sections.svg
```

Add `--rust-library /path/to/lib_dfn_clip.so` to compare both strict
clipping backends. {download}`Download the observations <observations_v1.json.gz>`.

```{toctree}
:hidden:

protocol
```
