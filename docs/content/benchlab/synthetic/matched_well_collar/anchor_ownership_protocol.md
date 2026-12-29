# Does the upper void disappear when its midpoint stops fitting?

[TopoMT #178](https://git.uibcdf.org/MolI/topomt/issues/178) · 28 December 2026

Reuse the [two well constructions](protocol.md), the two original
axial positions and the [selected upper void](volume_partition_protocol.md).
These are development controls with earlier results. Reserve one new
probe radius and one displaced point before checking the prediction.

## Inputs and predictions

Use the union of both earlier radius lists plus $9/64$ nm. In units
of $1/128$ nm the eight radii are 12, 14, 15, 16, 17, 18, 19 and 20.
Keep the 97 sites and the original hull. Only the four cardinal
atoms on the top layer differ between wells. At each radius follow
four fixed centers on the axis, with heights in units of $1/64$ nm.

| Height | Position | Prediction |
| ---: | --- | --- |
| 0 | Lowest vacancy | Closes before losing fit in the collared well. In both wells it touches at $1/8$ nm and is excluded thereafter. |
| 8 | Lower interlayer midpoint | Survives the split at $1/8$ nm. It still fits at $19/128$ nm. |
| 24 | Upper interlayer midpoint | Selects the upper void at $17/128$ nm. Loses fit at the new sample only in the collared well. |
| 23 | Displaced toward the lower layer | Belongs to the upper selection at $17/128$ nm. Still fits in that descendant at $9/64$ nm in both wells. |

At $9/64$ nm the expanded ordinary and enlarged radii are 17 and
18 in units of $1/64$ nm. The squared distance from the midpoint
to a cardinal atom on the roof is $16^2+8^2=320<18^2$. The displaced
point has squared distances $16^2+7^2=305>17^2$ below and
$16^2+9^2=337>18^2$ above. Check all atoms. The plane between the
upper and lower interlayer spaces is covered. The displaced point
must remain in a separate upper region of positive volume. Bound
the largest probe admitted anywhere in the upper slab using both
sheets and the axial clearance. In the collared well expect its
limit strictly between $9/64$ and $19/128$ nm.

## Checks and scope

Run the uniform well first. Use the independent finite validator on
the full hull, with outward volume intervals at most $10^{-9}$ nm³
wide for each component and their union. Retain the analytically dry
last sample. Check the predicted split and aperture inventory,
each fixed point and the inclusion of descendant witnesses in the
starting selections. Compare with the earlier records on shared cuts.

Receive strict DFND with SciPy/Qhull, shared faces, positive-area
dry adjacency, zero size filter and one worker. Compare Python and
Rust, wet and dry graph identities, public probe access, component
volumes and reachable mouths. A free point needs a matching
component in the same capture. An excluded point has no owner.
An enclosed point has an owner and an empty opening table.

For every radius report the open, enclosed and lost fractions of
the initial pocket. From $17/128$ nm onward also follow the upper
selection with its own denominator. Link descendants by inclusion
and check their independent locations. Count each descendant once
even when two positions select it. Preserve siblings with identical
volumes and different spatial ownership. A missing point cannot
establish disappearance. This test does not select a dominant
morphology or register a new feature.
