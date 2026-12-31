# Can a bend and an oblique neck be distinguished?

The [regular inference panel](../slotted_trench/trench_end_inference.md)
separated exposed trench ends from recesses whose interiors survive
closure. This comparison changes the geometry in two ways. The
exposed route turns between arms of different widths. The recess has
an uneven floor and an entrance oblique to the coordinate axes.

## Two open pieces at each end of the bend

Use the inferred course from the [unequal-arm trench](../bent_trench_width/index.md)
at 1.25 Å. Each end supplies its own local direction. A secant over
the course proposes a cut one probe radius from that end. Take a
free point from either side of this cut and check its full vertical
segment to the hull against every atom.

Both cuts split the original wet parent into two connected pieces.
At each cut, both pieces still meet the original mouth. The two
all-atom paths independently verify a way out on opposite sides.
The cleft-like and groove-like runs remain local shape observations
on one exposed parent. A section separating two pieces at the base
probe can leave both pieces open.

## An oblique entrance that closes around a surviving recess

Start from the lateral recess and raise one floor atom by one eighth
of the lattice pitch. Rotate and scale the geometry with an exact
3–4–5 similarity so the entrance is oblique in the received coordinates.
The original checked neck and its witnesses are withheld from the
section search. Keeping the mesh fixed, sample at 1.171875, 1.3671875
and 1.5625 Å. The last probe leaves one new enclosed descendant
while the exposed course retains the original mouth.

The captured mouth face supplies the plane in which to look for
directions. Candidate cuts come from the tangential hull normals
and source atom layers between the two descendants' projected
witnesses. One section survives the all-atom and base-partition checks.
It matches the independent plane $-4x+3y=25/8$ with coordinates in
nanometres. At the larger probe the entire plane is blocked.

| Support | DFND free-center volume (Å³) | Independent bounds (Å³), rounded outward |
| --- | ---: | ---: |
| Distal piece at 1.171875 Å | 154.807 | 145.143–168.509 |
| Enclosed descendant at 1.5625 Å | 92.461 | 78.574–109.093 |

The independent check uses the closed neck and covered outer walls
to certify enclosure of a point that still fits. The volume bounds
account for shifting the single floor sphere and then scaling the
entire model. The inferred section also isolates one mouthless piece
at the base radius. The other piece retains the original opening.

## Scope and reproduction

The bend test qualifies the two chosen end sections. Delimiting the
full shapes around the bend requires additional spatial evidence.
The oblique neck is parallel to a side of the transformed hull. A
neck that has no hull direction, or one whose boundary needs several
patches, calls for further tests. The checked outputs are BenchLab
measurements on the captured parents.

- {download}`Bent trench receipt <irregular_transfer_bent_v1.json.gz>`
- {download}`Oblique recess receipt <irregular_transfer_oblique_v1.json.gz>`

```bash
out=$(mktemp -d)
for case in bent oblique; do
    python -m devtools.benchlab.trench_irregular_transfer "$case" "$out/$case.json.gz"
done
```
