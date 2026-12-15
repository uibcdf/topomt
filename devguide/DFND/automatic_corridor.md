# A widest path with automatic endpoints

**14 December 2026 · [Forgejo #179](https://git.uibcdf.org/MolI/topomt/issues/179) · [Spatial step 4](spatial_characterization_itinerary.md#4-follow-a-corridor) · Partial**

[BenchLab](../../docs/content/benchlab/synthetic/two_chamber_tube/opening_points.md)
and its [independent reader](../../docs/content/benchlab/synthetic/two_chamber_tube/inspect_openings.ipynb)
continue the [fixed-end experiment](transverse_centering.md). This
is a synthetic development study. The strict graph, public API,
drawing defaults and feature assignments remain unchanged.

## Opening selection

The [protocol](../../docs/content/benchlab/synthetic/two_chamber_tube/opening_points_protocol.md)
at `3713abc` precedes the automatic experiment. The graph and the
received spheres supply the geometry. The earlier PDB and graph
identities are checked. The reference path and its endpoints stay
out of selection. Restrict the study to the unique component with two
openings. Keep all its patches, including those meeting on an edge.

On each complete supporting hull triangle the [search](../../devtools/benchlab/opening_points.py)
uses an equal-radius subset of sites including its three corners.
Clip the triangle to each site's nearest-center cell. Squared distance
to that site is convex, hence a maximum occurs at a vertex. The
largest value over the clipped polygons bounds the squared distance
to the nearest site from above. Add any omitted equal-radius site
that beats a proposed maximizer. Repeat until all ties survive.
The resulting upper bound is attained for that class. Other radii
can lower clearance. Test each candidate against **all atoms**, its
strict patch and its opening. Preserve every incident mouth patch
when deduplicating a coordinate. Mixed corner radii need another
bound. A blocked maximizer need not imply a blocked opening.

The [four-ring controls](../../docs/content/benchlab/synthetic/two_chamber_tube/throat_volumes.md)
at 2.15 Å recover both axial endpoints and both incident patches per
end on the 16- and 20-site meshes. Both models give a limiting radius
of 2.178300859 Å at the second ring. Even the narrower entry in
`narrow_interval` permits 2.178301157 Å, so rounding can hide the
interior restriction.

The [bend experiment](../../devtools/benchlab/automatic_corridor.py)
recomputes the graph distance proposal at 1.4 Å. Component 1 has
openings 2 and 3. Opening 1 belongs to a pocket. At 3 Å there is
no eligible pair. At 1.4 Å each opening yields two candidates.
Rows below use lexicographic order of the exact point triples.
All four attachments pass both filled triangle tests and the four
refinements resolve all 60 stations with a clear intervening strip.
These deformations apply at the original 1.4 Å probe.

| Pair | End radii (Å) | Attached path limit (Å) | Centered path limit (Å) | Limiting atoms after centering |
| --- | --- | ---: | ---: | --- |
| 0–0 | 3.05067, 2.37982 | 1.83188 | 2.37982 | 139, 140 |
| 0–1 | 3.05067, 3.06429 | 1.83188 | 2.88658 | 79 |
| 1–0 | 2.20417, 2.37982 | 1.83188 | 2.20417 | 5, 6 |
| 1–1 | 2.20417, 3.06429 | 1.83188 | 2.20417 | 5, 6 |

The best centered candidate is 25.39177 Å long with tortuosity
1.21040. Its minimum is inside zero-based segment 8 at arc length
13.04177 Å. This leaves 0.16409 Å between the candidate and the
weaker opening bound. The small change from the previous fixed-end
2.88645 Å result is below the section tolerance and involves
different endpoints.

## Independent obstruction and route

After measuring this gap we registered the [interior experiment](../../docs/content/benchlab/synthetic/two_chamber_tube/interior_bound_protocol.md)
at `23ea005`. Its [implementation](../../devtools/benchlab/interior_bound.py)
uses all 743 full-dimensional tetrahedra including dry ones. It
allows travel throughout each tetrahedron. Only the crossings
restrict this relaxed graph. Both terminal pairs of hull triangles
are included in full, even outside their free patches.

For a triangle with corners $a_i$ inside a circle of center $c$ and
radius $D$, let $x=\sum_i\lambda_i a_i$ be a point on the triangle.
Then

$$
\min_i\|x-a_i\|^2 \leq \sum_i\lambda_i\|x-a_i\|^2
=\sum_i\lambda_i\|a_i-c\|^2-\|x-c\|^2 \leq D^2 .
$$

Use the smallest enclosing circle and uniform atomic radius $R$.
A strict path with probe radius $r$ can only cross faces with
$D^2>(r+R)^2$. Search the sorted squared radii for a threshold
that disconnects the complete terminal sets. Every adjacent pair
with one tetrahedron on either side contributes to the cut. The
start side has 53 tetrahedra. Recompute the maximal nearest-corner
distance on each of the 73 cut triangles by polygon clipping. The
largest is on the face with source indices 64, 66 and 79. Other
atoms can only lower the upper bound.

The generator checks the original hull volume exactly, interior
face incidence and all supporting planes. The standalone notebook
instead checks strict sidedness of the 136 boundary triangles and
opposite neighbors across every interior face directly from the
PDB and the recorded mesh. The covering multiplicity is constant
away from the hull by cancellation across interior faces. A generic
point just inside an exterior triangle has multiplicity one. At
positive clearance a continuous path on this convex hull can be
perturbed to cross shared face interiors, even if the original
touches an edge. Terminal points can be approached through their
own incident tetrahedra. No path may use the ocean.

For the lower witness retain empty circumsphere centers in the
hull meeting the squared threshold. Adjacent centers have three
common nearest sites along their connecting segment by convexity
of the corresponding Voronoi cells. Use those sites for screening.
Try straight connectors from the two previously selected endpoints.
Breadth-first search connects them through 43 of the 176 retained
centers. These are geometric proposals. A center can lie outside
its own tetrahedron. Recover actual DFN incidence on the finished
curve in both directions, as for the 16-segment path.

The entire 26.93838 Å curve (tortuosity 1.28412) meets the threshold.
Exact quadratic signs and a separate closest-point calculation cover
all 6,336 atom–segment pairs. The contacts occur 13.48985 Å along
the curve inside zero-based segment 23. Exact squared distances agree
with the upper bound. The independent validator accepts the lower
adjacent binary64 probe and rejects the upper on that curve.
The supremum is **2.93295322968 Å** (rounded). Equality entails
contact. This is a statement about the two opening supports in this
fixed spherical model. No shortest-path, uniqueness, smoothness or
general unequal-radius guarantee follows. The cut and route give
separate bounds when equality cannot be established.

## View the routes in Jupyter

From a source checkout with MolSysViewer available, display one
scene per cell and call `view.close()` when done.

```python
from devtools.benchlab.route_view import scene

view = scene('widest')
view
```

| Scene | Geometry |
| --- | --- |
| `widest` | Automatic 44-segment path reaching the cut bound |
| `automatic` | Automatic 16-segment transverse refinement |
| `bend` | Earlier 16-segment route with supplied endpoints |
| `y` | Three supplied reference arms sharing the origin at 2.4 Å |
| `helix` | [Widest route and interior shortcut](helical_corridor.md) with common endpoints at 1.4 Å |

The [existing skeleton](../../topomt/dfnd/centerline.py) selects a
short route on the resident graph. The [addon](../../molsysviewer_topomt/render/_components.py)
can already draw its main tube and secondary branches. The
[study viewer](../../devtools/benchlab/route_view.py) instead feeds
rechecked polylines directly through the [unit-aware adapter](../../molsysviewer_topomt/render/adapters.py).
Draw one tube per arm, with a common station at a fork and separate
tags. The bend uses round joints at the original vertices. Use
0.35 Å drawing radii, no interpolation, translucent atomic spheres
and explicit nm even under a pm unit policy. Drawing thickness is
independent of probe capacity. A future branched result needs
supported shared vertices, separate edges and explicit cycles for
rejoining paths. Keep the original scientific route for all
measurements after any display simplification.

The [Y capture](../../docs/content/benchlab/synthetic/branched_tube_y/reference_arms.png)
tests the display of three known arms. Automatic localization of
the junction remains open. The [bend capture](../../docs/content/benchlab/synthetic/two_chamber_tube/widest.png)
shows the certified route. Inspected sibling checkout `3f0442d0`.
Local standalone HTML rendered in headless Chrome with software
WebGL. The captures retain a warning from exporter
`0.24.0+501.g2a58c31d` and browser bundle `0.25.0+24.g96a25901`.
These checks cover the shape payloads and those two renderings.
They leave cross-version parity and protein examples unqualified.

## Replay

Use the existing environment, one CPU and a task scratch directory.
Compare scientific fields separately from producer attribution.

```sh
python -m devtools.benchlab.automatic_corridor "$TMPDIR/opening_points_v1.json.gz"
python -m devtools.benchlab.interior_bound "$TMPDIR/interior_bound_v1.json.gz"
python -m devtools.benchlab.route_view y "$TMPDIR/y.html"
python -m devtools.benchlab.route_view widest "$TMPDIR/widest.html"
python -m pytest --receptor=llm -q tests/test_opening_points.py tests/test_automatic_corridor.py tests/test_interior_bound.py tests/test_benchlab_route_view.py
```

On Ixtlilton under `MolI_dev@3.14`, one idle-priority CPU used
39.62 s elapsed, 38.31 s user and 316896 KiB peak RSS for the
opening study. The interior experiment took 42.15 s elapsed,
38.26 s user and 310600 KiB peak RSS separately. These include
reconstruction, verification and passage replay. Neither study
needs Monte Carlo. No third-party engine was timed.

The 129 focused checks passed in 112.70 s elapsed with 486476 KiB
peak RSS. They cover the earlier controls, exact route and mesh
checks, unit changes, addon branch rendering, attribution and
reporting. A subsequent focused rerun also checks cut reconstruction
and a blocked connector. Ruff, targeted mypy and the single-worker
strict Sphinx build passed with offline Conda extensions. The
four downloads and two captures matched the sources. Replaying all
five notebook cells in an isolated directory reproduced the text
and figure byte for byte. Full-suite, package and platform checks
remain with the [normal validation cycle](../forgejo_receiving_2026_11_20.md).

## Next control

**Update, 14 December 2026.** The [helical transfer](helical_corridor.md)
below has been checked. Continue with the toroidal circuit.

Register the [helical tube](../../docs/content/benchlab/synthetic/helical_tube/index.md)
before transfer. At 1.4 Å distinguish the short hull route from the
nominal winding. At 2.2 Å retain the split opening, separate pocket
and void. Freeze the selected support, path class, endpoint policy
and budget first. Require bounds or an explicit gap, including
failure to construct a lower witness. Compare length and winding
as well as clearance. Keep transverse areas, wall assignment,
rejoining arms, unequal radii, both Y cuts and Rust timing open.
Stop for review on a conflict with the physical reference.
