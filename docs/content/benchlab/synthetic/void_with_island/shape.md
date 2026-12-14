# Can a probe sit at the center of its own cavity?

Imagine placing a probe at every allowed position in the [cavity with
an island](index.md), weighting equal volumes equally. The mean of
those positions is the **centroid**. Here it falls inside the solid
island at both probe radii. Yet a probe can move around the island in
one connected void.

```{figure} centroid_sections.png
:alt: Two sections through the island. Each orange cross falls inside the solid while a dark point marks a free probe center. The larger probe has less room.

Each section passes through the centroid and one checked free position.
The vertical direction is the original z axis. The horizontal points
toward that position in the xy plane, so the planes can differ. Teal
marks where the **center** of the probe fits. Gray includes the space
excluded by the probe radius. Positions are shown relative to the
midpoint of the centroid bounds. The rendering illustrates the geometry.
The checks use the full three-dimensional input.
```

## How much room is there?

| Probe (Å) | Free volume (Å³) | Centroid (Å) | Principal spreads (Å) | Centroid fits |
| ---: | ---: | --- | --- | --- |
| 1.4 | 1468.49 | (0.0142, 0.0019, −0.0044) | 3.980, 3.949, 3.938 | No |
| 2.2 | 470.61 | (0.0021, −0.0115, 0.0563) | 3.882, 3.773, 3.746 | No |

The larger probe loses **68% of the available volume**, yet the largest
spread falls by only 2.5%. Allowed positions still reach far from the
centroid in a much thinner layer. In both runs DFND supplies the same
free point near (−1.9255, 1.3429, 6.6137) Å. Use the full coordinates
in the files below for a clearance check.

The three spreads are standard deviations of the allowed centers along
perpendicular directions. A small spread means that the positions vary
little along that direction. Wall distances require a separate
clearance test. All three directions can be distinguished on these
fixed inputs. Since the spreads are close, even small changes in the
atomic positions could rotate the directions.

The independent reference finds one enclosed component at each radius.
Strict DFND agrees and registers one `Void`. The volumes and shapes
above come from integrating the allowed positions in the hull. We
check every point in the centroid enclosure against the expanded atoms
and separately locate a free witness in the DFN. The independent
connectivity check does not certify these moment integrals.

## Two ways to get a blocked centroid

In the [flattened cavity](../oblate_void/index.md) at 1.4 Å, two voids
have volumes of 3.3104 and 0.6836 Å³. Each centroid fits in its own void.
The volume-weighted mean of the two lies in excluded space. Here on the
island, **one** void already has a blocked centroid. A blocked centroid
alone cannot tell us how many connected regions we have.

The [six-carbon gate](../separated_gates/local_moments.md) gives a
second check. Its two halves have free centroids. Their shared average
is blocked both before and after the passage closes. For the
[paired tubes](../two_chamber_tube/throat_volumes.md) only the long
principal line is identifiable. The two transverse spreads are tied.

## What changes when we draw a chamber boundary?

The [staggered chamber](../chamber_with_staggered_arm_closures/cut_membership.md)
lets us vary two things independently. Keep the same central box and
compare five triangulations. At 0.9375 Å in the tighter model,
the largest integrated spread stays at 0.9510 Å to four decimals.
Giving each residence center equal weight instead gives 0.9303 to
1.3075 Å. Now vary the chamber limits across twelve assignments.
The integrated spread ranges from 0.9510 to 2.2839 Å. That second
range measures a change in the selected region.

The centroid bounds in two arms cross a plane between adjacent boxes.
A single box cannot contain the bounds. Checking the union resolves
both arms on each model. All twenty selected supports per model admit
their centroid. This does not favor any one cut.

## Inspect the measurements

[Run the offline inspection](inspect_shape.ipynb) to reconstruct
centroids from signed moments, recombine the voids and check the
box unions. For a standalone replay, save the
{download}`notebook <inspect_shape.ipynb>` and all seven files in the
same directory.

- Island at {download}`1.4 Å <shape_void_with_island_1_4_v1.json.gz>` and
  {download}`2.2 Å <shape_void_with_island_2_2_v1.json.gz>`
- {download}`Flattened void <../oblate_void/shape_oblate_void_v1.json.gz>`
- {download}`Gates and paired tubes <../separated_gates/shape_paired_v1.json.gz>`
- Staggered chamber with {download}`tighter <../chamber_with_staggered_arm_closures/shape_tight_v1.json.gz>`
  and {download}`wider <../chamber_with_staggered_arm_closures/shape_wide_v1.json.gz>`
  openings
- {download}`Centroid checks on box unions <../chamber_with_staggered_arm_closures/shape_seams_v1.json.gz>`

```{toctree}
:hidden:

inspect_shape
```
