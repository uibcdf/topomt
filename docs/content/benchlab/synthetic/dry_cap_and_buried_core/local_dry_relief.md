# A dry cap beside wet cells

Keep the [raised cube geometry](index.md) and a probe radius of
$1/8$ nm. Reduce all atomic radii except the tip to $1/16$ nm.
The top of the retained cube is still the plane $z=1$ nm and
the cap is still a square pyramid of volume $2/3$ nm³.
Set the tip radius to $45/32$ nm in one capture and to 1 nm in the other.

Only tetrahedra incident to the tip can contribute positive
volume above $z=1$. In the first capture the expanded tip ball
strictly contains every vertex of all six such tetrahedra.
The farthest squared vertex distance is $9/4$ nm² and the expanded
radius is $49/32$ nm. Convexity certifies the whole of each carrier
as dry. The point $(0,0,-3/4)$ nm is free inside the cube.
DFND records six positive-area shores between the dry cap
carriers and wet neighbors. The cap registers as a `Protrusion`
and preserves the existing wet features.

With the smaller tip radius, $(3/4,3/4,17/16)$ nm is strictly
inside the cap and outside every expanded atom. The same geometric
envelope now receives `wet_carrier` and registers no protrusion.
The dry qualification depends on the probe and the captured atom
radii as well as on the shape of the envelope.

```bash
python -m devtools.benchlab.local_dry_relief /tmp/local_dry_relief.json.gz
```

Download the {download}`local dry relief receipt <local_dry_relief_v1.json.gz>`.
