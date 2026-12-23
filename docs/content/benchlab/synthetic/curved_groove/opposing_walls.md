# Recognize facing walls along a depression

A compact well and an elongated trench can have the same depth and
width at a central section. The trench extends along an axis. Its
two banks should keep facing each other as we travel along that axis.
The compact well has a wall around the whole depression.

## Project the physical wall

Measure the boundary of the space available to the **center** of a sphere
of radius $r$. The wall consists of exposed patches of the atom spheres
expanded by $r$. For a planar facet of area $A_i$ with a unit normal
$\mathbf n_i$, its contribution along the unit direction $\mathbf u$
is $A_i|\mathbf n_i\cdot\mathbf u|$. Keep the facet position and use
normals pointing from the atom towards free space. Hull openings belong
to a separate boundary. Interior tetrahedron faces and artificial
section cuts contribute zero wall area.

Use the local transverse and longitudinal axes from the
[mouth-derived frame](inferred_frame.md). At each station, measure width
halfway along the straight descent to the first contact. Sample wall
facets from 25% to 75% of this depth, within one local width of the
station in plan. On each side, accumulate the projected area whose
normals point back towards the section. The projected area ratio
describes directionality. The signed contributions encode the position
of the walls. A round well can register inward area on both sides
of any chosen direction.

We approximate the exposed wall by subdividing an octahedron inscribed
in each sphere and assigning each facet the exposure of its spherical
centroid. The two resolutions on the matched controls use 2,048 and
8,192 facets per sphere. The projected areas are estimates. The chord
and escape certificates below use the original spheres.

## A controlled pair

Carve a stepped depression from a cubic grid of argon sites with a 2 Å
pitch and 1.88 Å atom radius. The compact control has radial steps around
one vertical line. Extend the same profile by 12 Å to each side along its
axis to form the trench. The central $yz$ cut has exactly the same
retained sites in both models. Use a 1.4 Å probe.

| Measurement | Compact well | Trench |
| --- | ---: | ---: |
| Depth | 11.40 Å | 11.40 Å |
| Width at half depth | 5.47 Å | 5.47 Å |
| Projected wall area across / along the trench axis | 1.00 | 2.56 |
| Horizontal orientation anisotropy | 0.000 | 0.603 |

The ratios pool facets over the middle depth band. The anisotropy is
$(\lambda_{\max}-\lambda_{\min})/(\lambda_{\max}+\lambda_{\min})$
for the horizontal block of the area-weighted normal second moment.
The compact model has square lattice symmetry, so its orthogonal
projections agree along the two grid axes.

Every point on the trench's median rectangle at $y=0$, $-12\le x\le12$ Å
and $9.45\le z\le15.15$ Å has positive clearance. The original atom grid
blocks both outer faces at $y=\pm16$ Å. A straight ray from each point on
the rectangle in each transverse direction therefore reaches a first
wall. The open segment between the two contacts belongs to the same
free region as the rectangle. These chords cover at least **136.8 Å²**
in projection. The certificate concerns this rectangle.

## Follow the two bends

At 1.4 Å, the local transverse projection exceeds the longitudinal
projection at all three stations in both bent depressions. The ratios
range from 1.48 to 1.60 in the shallow cut and 1.58 to 1.77 in the deep
cut. Both sides contribute inward-facing area at all six stations. All
six sections at 1.6 Å also show this pattern.

Measuring width halfway down puts the straight groove on a comparable
scale. A fixed offset of one probe diameter placed its section near the
floor and gave ratios overlapping the deep cut.

| Control at 1.4 Å | Depth / width at half depth |
| --- | ---: |
| Straight groove | 0.94–0.99 |
| Partly covered groove, visible part | 0.83–0.91 |
| Shallow bent groove | 0.46–0.53 |
| Deep bent depression | 1.74–2.00 |

The frame on the covered groove describes only the exposed portion and
misses the [known station under the roof](../partly_covered_groove/index.md).
The ranges describe sampled sections of four synthetic models. A whole
feature would require evidence between the stations, including under a
roof or around a bend.

## Check escape independently of shape

One point in the deep cut, at $(-5.625,-7.5,16.875)$ Å, admits a
probe larger than the largest sphere that can leave. Clip the planar
Voronoi cells of the upper lattice layer to the hull rectangle. The
maximum squared distance to the nearest roof atom is $153/256$ nm²,
attained directly above this point. The full atom set attains the same
bound there and clears the vertical segment up to that limiting radius.
All side and bottom faces are already blocked at the starting radius.
At the point itself the squared distance to the nearest atom is $81/128$ nm².

| Limiting radius | Value |
| --- | ---: |
| Escape | 5.850823 Å |
| Fit | 6.074951 Å |

The public probe profile returns an open `Pocket` at 1.4 and 5.85 Å,
an enclosed `Void` at 5.851 and 6.0 Å, and an excluded center at
6.075 Å. Strict clearance excludes tangency, so the reference trapping
interval includes the escape limit and ends just below the fit limit.
Their ratio agrees with local-capacity occlusion on this fixture.
The [three lower stations](local_sections.md#can-a-deep-station-trap-the-probe)
have equal fit and escape limits. The two results apply to different
points of the same depression.

## Interpretation

A **groove** candidate has length, exposure distributed along its course
and relatively shallow relief. A **cleft** candidate has two banks
facing one another at depth along a sustained part of the course. A
**pocket with restricted access** can be supported by closure of all
routes to an interior region that still fits the probe. Report the
affected support across radii. A cleft can contain such a region locally.
The measured values apply to synthetic controls. Catalogue promotion
still requires a held-out panel and coverage of the feature support.
The [follow-up](wall_extent.md) bounds wall pairing along the
construction course and measures the fraction of the original
open volume that becomes enclosed.

## Replay

The {download}`observations <opposing_walls_v1.json>` record input model
identities, the frame archive hash, sampled sections and strict public
anchor checks. The generator for the matched pair is in the replay
script. The frame samples use SciPy/Qhull and archived strict graphs.
New queries use the strict Python backend with one worker.

```bash
python -m devtools.benchlab.opposing_walls /tmp/opposing_walls_v1.json
```
