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
