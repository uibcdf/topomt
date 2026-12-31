# Can a bend and an oblique neck be distinguished?

The [regular inference panel](../slotted_trench/trench_end_inference.md)
separated exposed trench ends from recesses whose interiors survive
closure. Here the exposed route turns between arms of different
widths. The first recess has an uneven floor and an oblique entrance.
The second recess has a neck parallel to no face of the hull.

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

## Recovering a neck without a parallel hull face

Return to the same 233-atom lateral recess. Tilt the two exterior
walls while keeping the neck fixed, then apply the same oblique
similarity. No face of the center hull is parallel to the neck.
The probe again fits in the distal recess after the neck closes,
while the exterior course stays connected to the original mouth.

Use the 58 open and 34 enclosed witnesses at 1.5625 Å to compare
two proposal rules. Tangential hull normals generate zero candidate
cuts. The plane of a Delaunay face can supply a direction and offset
independently of any hull face. Grouping coplanar candidates yields
one plane supported by 56 distinct triangles. Its equation is
$-4x+3y=25/8$ in nanometres, matching the withheld geometric reference.

At 1.171875 Å the full all-atom plane has one connected free patch
of about 0.6432 Å². Cutting it separates a mouthless distal piece
from the approach, which retains the original mouth. At 1.5625 Å
the whole section is blocked and the distal free-center volume
survives as one enclosed region.

| Support | DFND free-center volume (Å³) | Independent bounds (Å³), rounded outward |
| --- | ---: | ---: |
| Distal piece at 1.171875 Å | 156.233 | 132.819–180.832 |
| Enclosed descendant at 1.5625 Å | 93.427 | 63.792–123.875 |

The wider bounds account for the hull tilt and the movement of
all spheres affected on the distal wall. Exact segment checks
establish the base approach and the roof escape at the larger
probe. The covered distal walls and blocked neck establish
enclosure of the independent distal witness.

## Scope and reproduction

The bend test qualifies the two chosen end sections. Delimiting the
full shapes around the bend requires additional spatial evidence.
The internal-neck test qualifies a cut with coplanar Delaunay
support. Cuts that lean relative to the mouth or need several
patches have their own acceptance checks. These are BenchLab
measurements on the captured parents.

- {download}`Bent trench receipt <irregular_transfer_bent_v1.json.gz>`
- {download}`Oblique recess receipt <irregular_transfer_oblique_v1.json.gz>`
- {download}`Internal neck receipt <internal_neck_v1.json.gz>`

```bash
out=$(mktemp -d)
for case in bent oblique; do
    python -m devtools.benchlab.trench_irregular_transfer "$case" "$out/$case.json.gz"
done
python -m devtools.benchlab.trench_internal_neck "$out/internal_neck.json.gz"
```
