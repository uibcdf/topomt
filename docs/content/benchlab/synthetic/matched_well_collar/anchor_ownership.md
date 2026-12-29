# Can a void outlive its midpoint?

Select the upper void of the [collared well](index.md) with a
1.328125 Å probe. Its midpoint is free and the void is called
`VOI-1` in this result. Increase the probe radius to 1.40625 Å.
The midpoint now overlaps an atom, yet **9.03% of the selected
void volume still fits**. The surviving upper region is `VOI-2`
in the new result. Selecting `VOI-1` again would pick the lower
region.

```{figure} anchor_ownership.png
:alt: At 1.40625 Å the collared upper void fits B but excludes A. At 1.484375 Å the uniform upper void fits A but excludes B. The lower void is outside this diagram.

Each teal line shows where the center can sit on the upper axis
at that radius, with contact excluded. The number under each ID
gives the three-dimensional volume available to the center in Å³.
The rows follow the upper selection in each well.
```

The two positions are only 0.15625 Å apart. At 1.484375 Å in the
uniform well, moving from the midpoint A to the displaced point B
would give the opposite error. A fits and B does not. A position
answers a local question. To establish that a region has disappeared,
follow its entire set of descendants.

## How to read a point and its region together

1. Use `get_probe_access_profile` at a fixed position. Read `fit`
   and `access` for each probe. An excluded point has no owner and
   its `openings` field is `None`. An enclosed point has an owner
   and an empty opening table. In these wells an open point can
   reach the single `MOU-1` of its capture.
2. Use `get_center_volume_balance` on the result **at the same
   radius**. Match the mesh, result and component keys before
   reading the volume. Only samples with `from_capture=True` refer
   directly to the starting registry.
3. To follow a feature between radii, check that a free point from
   each surviving component belongs to the selected earlier region.
   Increasing the radius only removes free space on this fixed model.
   A connected survivor therefore lies wholly in one earlier region.
   Count its volume once, even if several positions land in it.

The [probe series and prediction](anchor_ownership_protocol.md)
add a displaced position and one radius to the earlier studies.
At 1.40625 Å the collared upper void retains 0.002139 Å³ of its
0.023688 Å³ at selection. The lower sibling retains 0.021116 Å³.
Together they account for **0.5888% of the initial pocket** at
0.9375 Å. The 9.03% above uses only the upper void at 1.328125 Å
as its denominator.

## What remains of each original pocket?

The two original pocket volumes are 4.724006 Å³ and 3.949884 Å³,
respectively. Each row accounts for all of its own starting volume.
The final columns show which owner was found at the lower vacant
site and at the two interlayer midpoints. All three positions are
on the axis at heights 0, 1.25 and 3.75 Å.

| Probe (Å) | Open (%) | Enclosed (%) | Lost fit (%) | Lowest site | Lower midpoint | Upper midpoint |
| ---: | ---: | ---: | ---: | --- | --- | --- |
| **Uniform** | | | | | | |
| 0.937500 | 100 | 0 | 0 | POC-1 | POC-1 | POC-1 |
| 1.093750 | 39.0285 | 0 | 60.9715 | POC-1 | POC-1 | POC-1 |
| 1.171875 | 20.8437 | 0 | 79.1563 | POC-1 | POC-1 | POC-1 |
| 1.250000 | 0 | 9.4680 | 90.5320 | Contact | VOI-2 | VOI-1 |
| 1.328125 | 0 | 3.5564 | 96.4436 | Overlap | VOI-2 | VOI-1 |
| 1.406250 | 0 | 0.8940 | 99.1060 | Overlap | VOI-2 | VOI-1 |
| 1.484375 | 0 | 0.0722 | 99.9278 | Overlap | VOI-2 | VOI-1 |
| 1.562500 | 0 | 0 | 100 | Overlap | Overlap | Overlap |
| **Collared** | | | | | | |
| 0.937500 | 100 | 0 | 0 | POC-1 | POC-1 | POC-1 |
| 1.093750 | 0 | 36.5748 | 63.4252 | VOI-1 | VOI-1 | VOI-1 |
| 1.171875 | 0 | 18.7177 | 81.2823 | VOI-1 | VOI-1 | VOI-1 |
| 1.250000 | 0 | 7.9961 | 92.0039 | Contact | VOI-2 | VOI-1 |
| 1.328125 | 0 | 2.7264 | 97.2736 | Overlap | VOI-2 | VOI-1 |
| 1.406250 | 0 | 0.5888 | 99.4112 | Overlap | VOI-1 | Overlap |
| 1.484375 | 0 | 0.0432 | 99.9568 | Overlap | VOI-1 | Overlap |
| 1.562500 | 0 | 0 | 100 | Overlap | Overlap | Overlap |

In the collared well the mouth closes at 1.09375 Å. All four
positions still fit in one enclosed region. At 1.25 Å in both
wells the lowest site touches atoms and two enclosed regions
remain. The uniform regions then have identical volumes. Matching
by size would leave their identities ambiguous. At 1.484375 Å
the collared upper region is gone and its sibling still fits.

These controls distinguish mouth closure, a split, local exclusion
and loss of a whole region. They provide evidence for interpreting
access within a topographic feature. Choosing a shape for the whole
feature also requires [spatial evidence](../wet_morphology_controls/strip_coverage.md).

## Where does the upper region end?

There is an independent geometric answer for these wells. Let $h$
be the 2.5 Å lattice spacing, $a=h/2$ the ordinary atomic radius,
and $d$ the additional radius on the four cardinal roof atoms.
Here $d$ is zero or 0.15625 Å. Examine the slab between the planes
at heights $h$ and $2h$, for $1.25\le r\le1.5625$ Å.

At the lower plane every horizontal position has an atom within
horizontal distance $h$. At the roof, inside the vacant central
tile, a cardinal atom is within $h$. In the other tiles an ordinary
or larger atom lies within $h/\sqrt{2}$. The two planes therefore
block layers of thickness

$$
b=\sqrt{(a+r)^2-h^2},\qquad
t=\sqrt{(a+d+r)^2-h^2}.
$$

Even outside the central roof tile the stated thickness holds
because $t^2+h^2/2\le (a+r)^2$ over this range. Both bounds are
attained on the axis. While $b+t<h$, the open interval
$h+b<z<2h-t$ on that axis has positive clearance to every atom.
When the layers meet, they cover the entire slab, including
off-axis points. Solving $b+t=h$ gives the limiting probe radius

$$
r_*=\frac{1}{2}\sqrt{\frac{5h^2-d^2}{1-(d/h)^2}}-a-\frac d2.
$$

The uniform upper void and its midpoint both reach contact at
about **1.54508 Å**. In the collared well, the midpoint reaches
contact at **1.38883 Å** and the last free space in the upper slab
disappears at **1.47134 Å**. This continuous result follows from
the complete lattice layers. The volume fractions are measured
at the eight sampled radii only.

## Reproduce and inspect the evidence

For both wells the independent finite validator checked all 97 atoms
at each radius. Five cuts use the [earlier certified volume bounds](volume_partition.md)
after matching the geometry, topology certificate and original
positions. Three additional cuts supply new bounds. The strict
Python and Rust runs agree on the wet and dry graphs, 64 position
assignments, physical openings and volume partitions. Both use
SciPy/Qhull, shared faces, positive-area dry adjacency, one worker
and a zero size filter.

From the development checkout, use a fresh output directory `$out`
and set `$dfn_clip` to the release build of the strict clipping
extension. The replay reads the versioned references and the figure
reads the versioned replay results.

```bash
for name in uniform collar; do
    python -m devtools.benchlab.well_anchor_reference "$name" "$out/$name-reference.json.gz"
    python -m devtools.benchlab.well_anchor_ownership "$name" "$out/$name-owners.json.gz" --rust-library "$dfn_clip"
done
python -m devtools.benchlab.plot_well_anchor_ownership "$out/anchor_ownership.png"
```

| Well | New independent checks | Public profiles, owners and volume balances |
| --- | --- | --- |
| Uniform | {download}`Three reference cuts <uniform_anchor_reference_v1.json.gz>` | {download}`Eight radii <uniform_anchor_ownership_v1.json.gz>` |
| Collared | {download}`Three reference cuts <collar_anchor_reference_v1.json.gz>` | {download}`Eight radii <collar_anchor_ownership_v1.json.gz>` |

```{toctree}
:hidden:

anchor_ownership_protocol
```
