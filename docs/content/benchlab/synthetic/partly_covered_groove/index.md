# A groove with a partial roof

Can a probe escape this trench after losing its upward exit? Start
with the [surface groove](../surface_groove/index.md) and complete the
upper atomic lattice over one end. The roof adds 12 argon sites at
the original top height. It preserves every original atom, the floor,
the side walls and the exact atomic-center hull.

{download}`Covered PDB <input.pdb>` ·
{download}`Open PDB <../../../../../topomt/data/synthetic/surface_groove.pdb>`.

## A detour under the roof

At both tested probe radii, every point of the upper hull with
$x\leq-3.5$ Å is covered in the modified system. The other five
hull faces are covered in both systems. The proof checks the
complete lattice rectangles using maximum distance to a site.
Every path from the station near $x=-8$ Å in the covered system
must therefore move **more than 4.5 Å** along x before reaching the
exterior.

A thin prism at the original floor level remains free from
$x=-10.5$ to $x=-3.5$ Å in both systems. Its certified
volume is 0.028 Å³. Every point in the prism can go straight up in
the open trench. With the roof in place, each can go horizontally
to $x=4$ Å and then up. The exact all-atom checks establish the
same statement for every probe radius from the received 1.2 Å
through 1.4 Å.

At the covered station the fit limit is **1.47410 Å**. The
minimum clearance along the entire checked detour is attained at
the starting station and equals its fit clearance. Thus every
probe that fits at this station can leave through the same
detour. The calculation supplies a statement about the selected
station and a separate positive-volume path guarantee over the
specified prism and radius interval.

## Follow the opening in DFND

| Probe radius | Open model mouth area | Covered model mouth area | Area lost under the roof |
| ---: | ---: | ---: | ---: |
| 1.2 Å | 182.287 Å² | 104.587 Å² | 42.63% |
| 1.4 Å | 148.615 Å² | 84.103 Å² | 43.41% |

Both models have one `Pocket` and one `Mouth` under strict
shared-face DFND at both cuts. Within each capture the two
interior stations reach the same original mouth. Under reprobe,
spatial witnesses link the smaller mouth at 1.4 Å to its
ancestor at 1.2 Å. All comparisons use the center of the probe.

We also integrate the whole rectangular roof without using the
DFND boundary triangulation, then match the total and the
longitudinal area bands to the physical mouth. Both integrations
use the same planar area primitive. In the covered case the
3 Å bands centered at $x=-9$ and $-6$ Å lose all
their open area at both radii. The bands centered at $x=0,3,6,9$
Å retain the same area. Shifting the bands by 1.5 Å gives a second
check of the measured redistribution. The exact partial-roof proof
locates the guaranteed closed strip without relying on the bands.

## Compare the provisional shape names

The earlier local-capacity catalogue considers the interior-to-gate
capacity ratio first. Its open branch uses graph buriedness before
elongation. At 1.2 Å it registers `Groove` for the open model and
`Cleft` for the covered model. The buriedness increases from 6 to
13 graph steps while the elongation stays above 3.7 in both cases
and the floor atoms stay fixed. The principal local-capacity
labels are the same at 1.4 Å. The open model has two additional
small `OpenConcavity` entries under that policy at 1.4 Å.

This comparison shows how a roof can increase the number of
steps to the opening even when the probe still escapes whenever it
fits at the covered station. It gives a control for assessing
whether a future `Cleft` refinement needs evidence of a deep
depression between opposing walls in addition to graph buriedness.
[Current classification rules](../../../dfnd/classification.md#morphological-refinement).

The [matched bends](../curved_groove/local_sections.md) vary physical
depth while holding the opening and the plan fixed.

The [interior-course study](interior_course.md) recovers the hidden
stretch from DFN witnesses and verifies wall contacts along it and
a route to the original mouth.

## Replay

The [protocol](protocol.md) fixes the added atoms, probes, proof
supports and comparison policy. The download preserves the exact
models, interval bounds, both spatial grids, physical opening
correspondence and the local-capacity diagnostic.

```bash
python -m devtools.benchlab.partly_covered_groove observations.json.gz
```

Add `--rust-library /path/to/lib_dfn_clip.so` to compare both strict
clipping backends. {download}`Download the observations <observations_v1.json.gz>`.

```{toctree}
:hidden:

protocol
interior_course
```
