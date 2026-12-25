# Area across a gap between supplied footprints

Chains A and C each occupy a rectangle in the plane $x=-1/8$ nm.
Their $y$ ranges are $[-1/2,-1/4]$ and $[1/4,1/2]$ nm.
Both have $z$ range $[-1/4,1/4]$ nm. Chain B is on the opposite
plane and spans their full convex envelope.

| Declaration against chain B | Exact projected area in nm² |
| --- | ---: |
| Chain A | $1/8$ |
| Chain C | $1/8$ |
| Combined selection of A and C | $1/2$ |

The two supplied subfootprints are disjoint. Their areas sum
to $1/4$ nm². The convex envelope spans the known middle gap
and adds another $1/4$ nm². At a probe of 15 Å an expanded atom
covers all source centers and independently certifies the full
center hull as dry. This control separates the footprint
definition from the question of dry support.

```bash
python -m devtools.benchlab.local_polygonal_interface --footprint-gap /tmp/footprint_gap.json.gz
```

Download the {download}`footprint gap PDB <footprint_gap.pdb>` and the
{download}`exact area receipt <footprint_gap_v1.json.gz>`.
