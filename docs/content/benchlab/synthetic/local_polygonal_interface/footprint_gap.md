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

## Register the union of the supplied subfootprints

Use the same association between A+C and B. Supply A, C and B as
separate subfootprint selections. The registered union has area
$1/4$ nm² and retains two polygonal parts separated by the
middle gap. The convex envelope and the explicit union are
separate realizations of the same association.

In the second fixture, the facing strips on the A/C plane extend
to $y=1/8$ and $y=-1/8$ nm respectively. Each part then has area
$5/16$ nm². The shared strip is $1/4$ nm wide and $1/2$ nm high,
giving an intersection of $1/8$ nm². The union has area $1/2$ nm².
The exact dry sections cover that area once.

```bash
python -m devtools.benchlab.local_polygonal_interface --footprint-union /tmp/footprint_union.json.gz
```

See the [public example](../../../user/reading_topography.md#register-an-explicit-union-of-footprints).
Download the {download}`overlapping strips PDB <footprint_overlap.pdb>`
and the {download}`union receipt <footprint_union_v1.json.gz>`.
