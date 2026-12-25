# Directional discovery of dry relief

Search from positive $z$ and compare four roofs. The search proposes
groups of raised sites from exposed triangles and measures their
relief over the retained hull. All four models use the original
source indices and exact dyadic coordinates.

The separated control has a roof $z=2-|x|$ over the square
$[-1,1]^2$ in nm, with a bottom at $z=-1$ nm. Add two raised sites
$(\pm 1/2,0,7/4)$ nm. The rim ridge at $x=0$ is higher
than both tips. On each side, the tip adds a pyramid over a
facet of projected area 2 nm². Its vertical height above that
facet is $1/4$ nm. Its volume is $2(1/4)/3=1/6$ nm³.
The open cap interiors are disjoint. The expanded sphere of
one corner site covers every center and therefore their full hull.

| Control | Candidates | Exact volume in nm³ | Subset evidence |
| --- | --- | --- | --- |
| Unraised folded roof | None | — | — |
| Two tips on a common folded roof | One group | $5/6$ | The two individual hypotheses overlap by $1/54$ and leave $14/27$ unassigned |
| A coplanar middle site added to the common roof | One group | $5/6$ | The extremal hypotheses have zero overlap and leave $2/3$ unassigned |
| Two tips separated by a higher ridge | Two groups | $1/6$ each | Their interiors are disjoint |

The common-roof results reuse the exact
[competing extent reference](competing_relief.md). The probe-wet
negative test uses the [local dry control](local_dry_relief.md) and
keeps the candidate geometry with status `wet_carrier`.
Every candidate uses the captured query for qualification.

```bash
python -m devtools.benchlab.directional_dry_relief /tmp/directional_relief.json.gz
```

Download the {download}`directional relief receipt <directional_relief_v1.json.gz>`.

## Change the viewing direction and nearby samples

The raised cube from the [original study](index.md) has a square
base at $z=1$ nm and one tip above its center. Looking along positive
$z$ puts the tip strictly inside the projected outline. In the view
along positive $x$ the same tip lies on the outline, and the search
returns no candidates. Both views use the same mesh and probe.

Measure the recovered cap at $z=5/4$ nm. In a square pyramid with
tip $(x_t,y_t,h)$, let $t=(z-1)/(h-1)$. The section is a square
centered at $(t x_t,t y_t)$ with half-width $1-t$. The entire cap
above $z=1$ has volume $4(h-1)/3$ nm³. These expressions give
independent checks of both extent and position.

| Control | Cap volume in nm³ | Section $x$ limits in nm | Section $y$ limits in nm |
| --- | ---: | --- | --- |
| Original | $2/3$ | $[-1/2,1/2]$ | $[-1/2,1/2]$ |
| A coplanar sample added to the side | $2/3$ | $[-1/2,1/2]$ | $[-1/2,1/2]$ |
| Tip shifted by $1/16$ nm along $x$ | $2/3$ | $[-15/32,17/32]$ | $[-1/2,1/2]$ |
| Tip raised by $1/16$ nm | $3/4$ | $[-5/9,5/9]$ | $[-5/9,5/9]$ |

The side sample belongs to the same raised group and changes the
carrier count from six to nine. The section bounds agree exactly.
Moving the tip laterally preserves total volume and translates
the section by $1/32$ nm. Each hull is independently dry because
one expanded atom contains all of its centers.

```bash
python -m devtools.benchlab.directional_dry_relief --sensitivity /tmp/relief_sensitivity.json.gz
```

Download the {download}`directional sensitivity receipt <directional_sensitivity_v1.json.gz>`.

## Compare qualified extents in three dimensions

Apply $(x,y,z)\mapsto(x+z,y,z-x)$ to the raised cube. The base
plane of the cap becomes $x+z=2$ nm. The apex projects strictly
inside the footprint in both the positive $x$ and positive $z$
views. The transform has determinant 2, so the exact volume
of the cap is $4/3$ nm³. Both searches recover the same source
tip and common volume in one capture.

Cross-mesh comparisons use the stored nm coordinates. Intersect
the convex pieces of the two qualified dry extents, including
pieces from different tetrahedra. The intersection and both
one-sided differences quantify agreement in volume over the
entire support.

| Compared with the original raised cube | Shared volume in nm³ | Symmetric difference in nm³ |
| --- | ---: | ---: |
| Coplanar sample added | $2/3$ | $0$ |
| Tip shifted laterally by $1/16$ nm | $2144/3267$ | $68/3267$ |
| Tip raised by $1/16$ nm | $2/3$ | $1/12$ |

For the lateral shift, the horizontal sections have side
$2(1-t)$ nm and relative displacement $t/16$ nm, with
$t=2(z-1)$. Integrate their common rectangle from $t=0$ to
$t=32/33$ with $dz=dt/2$. The raised cap contains the original
cap. The extra volume lies entirely in the raised support.

```bash
python -m devtools.benchlab.directional_dry_relief --comparison /tmp/relief_extent_comparison.json.gz
```

Download the {download}`exact extent comparison receipt <extent_comparison_v1.json.gz>`.

## Follow several relief candidates across views

Start with the square roof and two tips separated by its ridge.
The two roof faces before tilting have equation
$z=2-|x|/4$. The tips at $x=\pm1/2$ sit $1/16$ nm above
their respective faces. Each lifted pyramid has projected base
area 2 nm². Applying the determinant-2 transform gives a volume
of $1/12$ nm³ per cap. Both positive $z$ and positive $x$ views
recover both caps. The two matching intersections are $1/12$
nm³ and the crossed intersections have zero volume.

Make the left face steeper by using $z=2+x$ for $x<0$.
Raise the left tip to $1/4$ nm above that face and retain the
right half of the previous geometry. The tilted left cap has
volume $1/3$ nm³. Its tip lies on the projected outline in the
$x$ view and only the $z$ view proposes it. The right cap
retains the $1/12$ nm³ match in both views.

Each link is a measured intersection. Several links involving
one candidate can coexist when geometry permits competing
supports.

```bash
python -m devtools.benchlab.directional_dry_relief --matches /tmp/relief_direction_matches.json.gz
```

Download the {download}`directional match receipt <directional_matches_v1.json.gz>`.
