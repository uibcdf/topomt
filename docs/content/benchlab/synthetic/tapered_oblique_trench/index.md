# A cleft and a widening groove in an oblique trench

Can the volume attributed to a cleft and a groove survive a change in
where we cut the pocket for measurement? The
[right-angle trench](../bent_trench_width/extent.md) showed why this
matters. Subdividing the groove near its start led it to claim part
of the far end of the narrow arm.

## Change the bend and measure its local shape

The new control uses a 2.5 Å cubic lattice. The atoms and the probe
each have radius 1.25 Å. The floor is complete. Above it, the narrow
branch is straight and the outgoing branch follows an oblique
centerline with slope $dx/dy=1/4$. The half-width of the construction
increases by a quarter lattice pitch per row until it reaches 3.5
pitches. Sampling the continuous boundary on the lattice gives
stepped walls. The exact geometry and the tested probe radius are
available through the fixture below.

First establish two physical windows on the clear parts of the
course. Measure depth from the roof and width in the local transverse
direction at half depth. The values below are bounds over the
selected spans, in Å and rounded outward.

| Case | Window | Depth | Width |
| --- | --- | ---: | ---: |
| Right angle | Narrow arm | 7.50–7.84 | 5.49–6.47 |
| Right angle | Wide arm | 7.50–7.84 | 10.49–11.47 |
| Oblique taper | Narrow arm | 7.50–7.84 | 5.49–6.47 |
| Oblique taper | Wide arm | 7.50–8.48 | 10.68–17.32 |

Each polyline between the two arms clears all expanded atomic spheres.
The straight chord between its endpoints is blocked. The two shape
observations describe the tested windows on a single open pocket.

## Fix the sections before subdividing the volume

Place three transverse sections at one quarter, one half and three
quarters of each declared window. Select the connected free patch
that contains the course on its plane. Keep a connected volume
part only where it lies in the window and intersects that patch at
every station. These stations and their witnesses define the
measurement before adding any extra volume cuts.

Add two cuts inside the arm windows and map each refined part to
its original connected part by the plane sides and a strictly free
witness. Reconcile the original volume intervals and opening
incidence for every mapped part. The floor and column calculation
provides independent bounds on the volume of every original sector.
Each arm also contains a separately checked clear box. Exact witnesses
locate the turn and both ends in the unassigned volume.

The arrangements have five and seven connected parts, respectively,
in each geometry. Both reproduce the volume balance below. All volumes
are for the **probe center**, in Å³. The windows cover narrower,
explicitly specified parts of the course than the earlier right-angle
study. Each clear reference box is recovered in full.

| Case | Cleft window | Groove window | Unassigned | Whole pocket |
| --- | ---: | ---: | ---: | ---: |
| Right angle | 419.96 | 1007.62 | 1257.16 | 2684.74 |
| Oblique taper | 419.96 | 1315.77 | 1464.45 | 3200.18 |

The unassigned volume has three connected groups, witnessed at the
turn and the two ends. In the oblique case it accounts for 45.76% of
the pocket. The physical windows keep the far narrow end outside
the groove attribution. These bounds describe the declared
measurement windows at one probe size.

## Read the result from its Topography pocket

The reader starts from the original registered pocket ID and checks
the public plane partition and the local routes. It binds the two
observations and the unassigned parent volume to the captured support
and opening. BenchLab checks that this evidence can be read after
restoring the trusted snapshot under pm and renaming the pocket and
mouth.

The two rows with a shape carry their attributed volumes. The third
row marks the unresolved turn and reports the unassigned volume of
the **whole parent**, including the two ends. Read the same record
from the working capture with the BenchLab replay:

```python
from devtools.benchlab.fixed_course_extent import study

result = study('oblique')['readback']
for observation in result['observations']:
    print(observation)
```

This reader demonstrates how the measurements can accompany a live
`Topography` capture with the existing public partition and route
queries. The course and windows are specified for the experiment.

## Reproduce the comparison

- {download}`Right-angle receipt <right_angle_v1.json.gz>`
- {download}`Oblique taper receipt <oblique_v1.json.gz>`

```bash
out=$(mktemp -d)
python -m devtools.benchlab.fixed_course_extent right_angle "$out/right_angle_v1.json.gz"
python -m devtools.benchlab.fixed_course_extent oblique "$out/oblique_v1.json.gz"
```

The [inferred-window comparison](inferred_windows.md) holds out the
specified windows and uses them to assess automatic recovery.

```{toctree}
:hidden:

inferred_windows
```
