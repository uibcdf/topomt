# Recover a dry cap supported by several atoms

Use the [folded reference](folded_reference.md) and place two sites
at $(0,\pm1/2,3/2)$ nm. A matched variant adds $(0,0,3/2)$ nm
on the segment between them. The unraised control places all three
at $z=1$ nm. The same atomic radii and probe cover the complete
center hull in all three captures.

## Identify the complete group

Use the supplied upward direction to find the sites on the exposed
upper hull. Set aside sites whose projection is strictly inside the
footprint and reconstruct a reference hull from the remaining sites.
Keep the set-aside sites that rise above this reference and group them
through observed exposed edges. Recover the reference after removing
the single connected group. If several groups compete, the study
reports unresolved scope. The unraised control yields no group.

| Raised case | Source atoms in the group | Volume lost when removing each site individually in nm³ | Volume of the whole cap in nm³ |
| --- | --- | --- | ---: |
| Two sites | 14, 15 | $1/6$, $1/6$ | $5/6$ |
| Three coplanar sites | 14, 15, 16 | $1/12$, $0$, $1/12$ | $5/6$ |

The middle site participates in the exposed support of the second
cap. Its individual removal preserves the hull. A grouped calculation
recovers both the membership and physical extent in this case.

## Check the extent in two ways

In nm coordinates, put $h=(1-|x|)/2$ on each half of the folded
footprint. The analytical vertical thickness is
$\min(h,1-|y|)$ on $|x|,|y|\leq1$. Integrating over $y$ gives
$2h-h^2$. Each half contributes $5/12$ nm³.

Clip the dry carriers in the captured mesh against the two recovered
reference planes. The sum equals the analytical volume and the
difference of two independently checked hull volumes. Both caps
project to 4 nm². The two-site and three-site captures have 11 and
14 dry carriers with positive clipped volume, respectively.

Reverse the three-site input and save and restore its capture. The
group source IDs, physical extent, and projected footprint agree.
Readback preserves the reversed capture's carrier records in the
picometre unit policy. This is a bounded candidate with a supplied
direction and a single group. Automatic direction selection and
admission as a public convexity remain separate.

## Reproduce the study

Use SciPy/Qhull and one strict Python worker from the repository root.

```bash
python -m devtools.benchlab.multisite_dry_relief /tmp/multisite_relief.json.gz
```

Download the {download}`multisite relief receipt <multisite_relief_v1.json.gz>`.
