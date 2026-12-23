# How far do the walls face each other?

The [wall orientation study](opposing_walls.md) found facing banks at
selected sections of the two bent depressions. It also identified one
point that still fits the probe after the last route to the exterior
closes. This study measures the extent of the paired walls and the amount
of volume that remains habitable after closure.

## Pairs of wall contacts on a continuous course

Use the three legs of the [construction course](local_sections.md) and
horizontal bands one quarter lattice pitch thick. At each point in the
vertical plane of a leg, send two opposite horizontal rays normal to
that leg. A point qualifies when it has strict clearance and both rays
meet an expanded atom within the stated reach. Each leg uses its own
transverse direction at the turn.

For each band, bound the length along the leg that qualifies at **every
height** in the band. A sphere supplies a lower bound on a blocker
interval by taking the farthest height in the band from its center. The
upper bound uses the necessary condition that the midpoint section has
two hits and its center fits. Union the blocker intervals on each side,
intersect both sides and remove occupied center intervals. All sphere
radii and the square-root bounds used to construct these intervals are
rational. The study records each certified interval along its own leg.

A control puts two equal spheres on opposite sides of a straight course.
With their projections aligned, they supply a positive paired interval.
Translate one sphere along the course so the projections are disjoint
and the paired length becomes zero. The sphere orientations and areas
are identical before and after the translation.

Sum the lengths weighted by band height to measure **support in the
course plane**. This area describes the vertical patches of the course
that have paired hits throughout each band. It differs from the area
of the curved atomic walls.

| Probe | Transverse reach | Shallow support | Deep support |
| ---: | ---: | ---: | ---: |
| 1.4 Å | 2.8 Å | 0–0.48 Å² | 0–0.48 Å² |
| 1.4 Å | 4.2 Å | 14.36–23.38 Å² | 50.44–76.01 Å² |
| 1.6 Å | 3.2 Å | 2.03–10.05 Å² | 6.21–17.00 Å² |
| 1.6 Å | 4.8 Å | 99.00–132.23 Å² | 388.74–473.74 Å² |

At the wider reach, five bands in the shallow cut and seventeen in
the deep cut have positive certified length at both radii. Different
sections of the course can contribute at different heights. The
shorter reach gives overlapping area bounds. The model geometry is
fixed in each radius sweep. Increasing the probe thickens the excluded
atomic balls and changes the ray reach, which is set in probe
diameters. The comparison uses a known course and covers the declared
band heights. The [matched roof study](../partly_covered_groove/interior_course.md)
recovers the missing stretch from interior DFN witnesses. A transferable
scale still requires controls at other widths and shapes.

## Enclosure as a share of the initial depression

The deep model has one open component at 1.4 Å with 5,319.18 Å³
available to the probe center. Reuse the same triangulation and atoms
for all cuts. Every larger-probe center is in the original component
because the free sets are nested and there is only one initial finite
component. Read the volume of the open and enclosed components from
`Topography.get_center_volume_balance()`. Divide enclosed volume by
this fixed initial volume to measure how much of the original
depression survives as enclosure.

| Probe | Open / enclosed components | Fits (Å³) | Enclosed (Å³) | Enclosed as % of the initial volume |
| ---: | ---: | ---: | ---: | ---: |
| 1.4 Å | 1 / 0 | 5,319.18 | 0 | 0 |
| 2.2 Å | 1 / 0 | 3,687.98 | 0 | 0 |
| 3.4 Å | 1 / 0 | 1,853.84 | 0 | 0 |
| 4.6 Å | 2 / 0 | 509.81 | 0 | 0 |
| 5.5 Å | 2 / 0 | 50.11 | 0 | 0 |
| 5.85 Å | 1 / 3 | 1.28013 | 0.04101 | 0.000771% |
| 5.851 Å | 0 / 15 | 1.25658 | 1.25658 | 0.02362% |
| 6.0 Å | 0 / 3 | 0.03484 | 0.03484 | 0.000655% |
| 6.075 Å | 0 / 0 | 0 | 0 | 0 |

At 5.85 Å, the original anchor still communicates with the exterior and
other parts are already enclosed in the strict DFND result. At 5.851 Å,
the complete hull is closed and **all remaining habitable centers** are
enclosed. The same volume represents only **0.02362% of the initial
feature**. Counts and volumes describe the sampled radii. This sweep
does not locate every earlier transition or a maximum over radii.

### Independent bounds on the small remnant

Subdivide each original lattice cube into dyadic boxes. Compare exact
integer squared distances from every relevant atom to the nearest and
farthest points on each box. A box that clears all atoms contributes
to both bounds. A box fully covered by one expanded atom contributes
zero. At the subdivision limit, unresolved boxes contribute only to
the upper bound. This check uses the atomic geometry without using
tetrahedra or region assignments.

At 5.851 and 6.0 Å the independently closed hull equates fit and enclosed
volume. The independent bounds are 0.866–1.794 Å³ at 5.851 Å and
0.0132–0.0725 Å³ at 6.0 Å, rounded outwards. They bound the trapped
fraction at 5.851 Å between 0.0150% and 0.0363% of the original volume.
At 6.075 Å the box check
proves no positive-volume free space. At 1.4 Å the box check encloses
the public baseline. This second calculation checks the scale of the
volume and the exact zero. The precision and the component counts in
the table come from the public DFND query. The earlier open/enclosed
split at 5.85 Å remains a DFND observation.

## Implication for morphology

The deep cut supports an extended pair of banks and a local difference
between the radii for fit and escape. Reporting the original volume
fraction shows how small the trapped part is at the measured scale.
The two observations support separate descriptions of the shape and
its access restrictions. A catalogue refinement needs comparable
support on held-out geometries and a policy for selecting the radius
range.

## Replay

The {download}`frozen observations <wall_extent_v1.json.gz>` include the
rational band intervals, the model identities, the volume balance and
the independent bounds. The volume cuts use SciPy/Qhull and the strict
Python backend with one worker.

```bash
python -m devtools.benchlab.wall_extent /tmp/wall_extent_v1.json.gz
```
