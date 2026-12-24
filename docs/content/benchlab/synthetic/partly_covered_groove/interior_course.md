# Recover the groove beneath the roof

A frame inferred from a physical mouth follows the exposed part of
this depression. The probe can also travel under the partial roof.
Recover a course from the interior DFN witnesses and compare both
descriptions at 1.2 and 1.4 Å.

## Select and check the course

Start with the strict `Pocket` and its original `Mouth`. Use the
plane of the physical mouth for a reference direction. Take the
witnesses of wet regions and incident interior patches at least
half a probe radius inwards from that plane. Project their
positions into the mouth plane and estimate the dominant axis
from the two-dimensional covariance. This trial requires a positive
dominant variance at least twice the second variance.

Connect witness pairs when their straight segment has positive
clearance against the expanded atom balls. Try maximum edge lengths
of two, three and four probe radii. Choose the first graph with
a connected span covering at least 95% of the sampled projection.
Join the extremal witnesses in that graph by its shortest path.
Replace consecutive edges by a chord only when the complete chord
clears the atoms. The resulting course is a witnessed path on the
captured feature. Variance and span are tests on the sample of
witnesses. The route does not establish the full extent or the
geometric centerline.

The compact well supplies a control for abstention. Its four
interior witnesses project to one point, so the trial returns no
planar direction. With a two-radius edge limit the covered groove
creates four fragments at each probe, spanning at most 47% and 43%
of the sampled projection, respectively. Three radii connect the
complete sampled span at both probes. These fragments describe the
auxiliary search, while the strict DFN reports one wet component
throughout.

## Where does the path go?

| Model | Probe | Mouth course along x | Interior course along x | Distance from the reference station to the interior course |
| --- | ---: | ---: | ---: | ---: |
| Open | 1.2 Å | −9.5 to 8.5 Å | −11.5 to 10.0 Å | 1.52 Å |
| Open | 1.4 Å | −9.5 to 8.5 Å | −11.0 to 10.0 Å | 1.84 Å |
| Covered | 1.2 Å | −0.5 to 8.5 Å | −11.0 to 10.0 Å | Below coordinate rounding |
| Covered | 1.4 Å | −0.5 to 8.5 Å | −11.0 to 10.0 Å | Below coordinate rounding |

The atom model and the mouth supply the course proposals. The
[reference station and roof limit](index.md#a-detour-under-the-roof)
enter only when evaluating the paths. In the covered model the inferred
path agrees with the known station at $x=-8$ Å to within the rounding
of the received coordinates. A checked segment joins that station
to the path. Its upward ray hits the roof, and a checked path goes
from the interior course to the original mouth at both radii.
`Topography.get_feature_route_clearance()` confirms the physical
opening at the endpoint.

The open control has a direct upward exit at the same reference
station. Its inferred span passes above the station at both radii.
The reference station therefore lies more than one probe radius
away from the open inferred path. An inferred course supplies one
representative trajectory through a volume that can support many.

## Measure both walls under the roof

In the band $x\leq-3.5$ Å, the covered course has **7.50 Å** of
continuous length with a wall within reach on both sides at both
probe radii. The two horizontal rays are normal to each leg in plan
and extend to one and a half probe diameters. The proof bounds the
intervals along each leg where a translated ray intersects an
expanded atom. Intersect the intervals for the two sides. This
verifies the intervening segment between stations, including
tangencies under the strict contact convention.

Within the same x band, the open control also has wall pairs along
its course, covering about 8.02 Å and 7.58 Å at 1.2 and 1.4 Å. The
open route is higher and slightly oblique, so these are
lengths on separate routes. The controlled roof preserved the walls
and floor. It changed access and graph depth, while the interior
search recovered the hidden bilateral support. The measurements
concern a selected course and one planar-opening family. Coverage of
more complex openings and candidate routes on other geometries need
separate controls.

The [transfer study](../wet_morphology_controls/folded_and_covered_transfer.md)
compares shifted points from the same interior course with and without
roof atoms and checks the detour from each retained station.

## Replay

The {download}`frozen observations <interior_course_v1.json.gz>`
contain the sampled span, route geometry, atom identities and public
opening checks. The runs used the strict Python backend with one
worker and SciPy/Qhull triangulation.

```bash
python -m devtools.benchlab.interior_groove_course /tmp/interior_course_v1.json.gz
```
