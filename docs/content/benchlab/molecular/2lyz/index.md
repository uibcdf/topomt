# Two inner mouths in hen egg-white lysozyme

OpenCASTp, using its `literature` definition, reports two mouths for one channel in archived 2LYZ.
Strict DFND locates one connected opening on the convex hull for
the wet component at the same site. The comparison uses the same
1,001 heavy protein atoms, with the 101 crystallographic waters
excluded, and the same radii, frame and 1.4 Å probe.

Six of the channel's fourteen alpha-mesh carriers share their
source atoms with strict DFND component 8. The actual mouth
triangles give a more direct spatial check. The probe center fits
at an exact witness on each triangle. All three witnesses lie
inside the atomic-center hull in that same component. Opening 15
is its only connected hull opening and uses three triangular
supports.

| OpenCASTp mouth | Source atom triplets, zero-based | Example free witness in Å |
| --- | --- | --- |
| 1 | (375, 477, 558), (375, 557, 558) | (14.5231, 19.0817, 33.2339) |
| 2 | (375, 381, 557) | (16.1277, 17.7668, 31.2678) |

The straight segment joining the two example witnesses collides.
A five-segment polyline joins them strictly within the hull and
clears every expanded atomic sphere. Independently checked
polylines lead from each witness to the same point on the hull, near
$(17.4938,17.9507,31.9823)$ Å. The endpoint is on the shared edge
**368–556** between two triangles of opening 15. All 1,001 centers
lie on or to the interior side of each supporting plane. Counting
the two incident triangles separately would count this exit twice.
The two inner surfaces and the one
exterior opening are compatible with this geometry. Agreement of
the complete feature volumes remains open.

## Replay

The receipt records the PDB and prepared-array hashes, exact
coordinates and comparator revision. Use the Python OpenCASTp
route from that revision in an isolated source export. TopoMT uses
strict shared faces and SciPy/Qhull.

```bash
out=$(mktemp -d)
revision=a5422a58f834b75d61711a02c2b76d03c849e967
git -C ../opencastp archive "$revision" src | tar -x -C "$out"
PYTHONPATH="$out/src" python -m devtools.benchlab.molecular_mouth_pilot \
    2lyz "$out/2lyz.json" --comparator-revision "$revision"
```

{download}`Archived 2LYZ input <../../../../../topomt/data/CASTpFold_server/2lyz.zip>` ·
{download}`Matched mouths and certified routes <mouth_pilot.json>`

## Bounds along the verified routes

For every atom, find the closest point on each complete segment,
subtract its van der Waals radius and take the smallest clearance.
This gives the probe-size limit of the specified route.

| Route | Probe limit bracket (Å) |
| --- | ---: |
| Direct segment between the inner mouths | 1.316775–1.316776 |
| Five-segment interior detour | 1.407419–1.407420 |
| First inner mouth to the common hull exit | 1.425614–1.425615 |
| Second inner mouth to the common hull exit | 1.428154–1.428155 |

The interior detour establishes a lower bound on the best route
between the anchors. Its clearance only limits that specific path.
The public query assigns both anchors to `POC-8`, with 17 support
atoms, 15 atoms with a physical wall patch and a center volume
of about 5.626 Å³ at 1.4 Å.

{download}`Route bounds, atom roles and matched replay <static_panel_v1.json>` ·
[Three-structure comparison](../static_comparison.md)

Continue with the [fixed-start escape and original MOLE comparison](escape_and_mole.md)
to follow both interior sites as the probe grows.

```{toctree}
:hidden:

escape_and_mole
```

## Expanded molecular comparison

[Twenty-system comparison](../provider_comparison_20.md) ·
{download}`Matched provider receipt <provider_panel_v2.json.gz>`
