# Can a probe leave when the way straight up is blocked?

Place the probe below a long, narrow opening and try to move
straight up. At a radius of **1.25 Å** the probe touches both sides
of the opening. Move sideways by just **0.9375 Å** before rising
and the probe escapes. Six such exits reach the exterior.
At **1.5625 Å** the probe still fits inside, but all six exits
have disappeared.

The [whole-shape study](whole_shape_admission.md) checks how much
of each open trench the measured course can explain, and whether
it can trap a probe as the radius grows.
The [end-wall study](trench_ends.md) extends the course and checks if
the remaining space behaves like a recess behind a neck.

```{toctree}
:hidden:

whole_shape_admission
trench_ends
trench_end_inference
```

The experiment also asks whether we can tell a shallow groove
from a deep slit using their local width and depth. The comparison
uses four new inputs. We fixed [their geometry and predictions](#geometry)
before asking DFND for the answer.

```{figure} slot.png
:alt: Top view of the opening at three probe sizes. The central exit disappears when one strip breaks into six windows. All six disappear at the largest probe.

The view shows a band across the top of the model. Teal marks
positions where a probe center can cross the hull. White dots
mark successful routes and the red cross marks the blocked
straight exit. All three rows use the same length scale.
```

## Follow one interior

The atoms stay fixed. Each probe radius gives a new capture.
The interior remains one connected region. What changes is its
connection to the exterior.

| Probe radius (Å) | Hull openings | Vertical route | Public parent | Center volume (Å³) |
| ---: | ---: | --- | --- | ---: |
| 0.9375 | 1 | Clear | `Pocket` (`POC-1`) | 597.867 |
| 1.25 | 6 | Contact | `Channel` (`CHA-1`) | 461.018 |
| 1.5625 | 0 | Overlap | `Void` (`VOI-1`) | 347.584 |

The middle row counts six ways across the same upper face. A probe
entering one of these windows can move inside the trench and leave
by a different window. The [paired recesses](../trench_and_recess/paired.md)
illustrate a different arrangement. Two entrances inside the hull
share a single exterior opening there.

Removing just the two rows that form the rim leaves a **deep trench**
with a single opening at all three radii. At the largest radius
the two routes nearest the ends hit the end walls, while five
other routes still reach the exterior.

## Can depth and width distinguish these shapes?

We first supplied a central strip 8.75 Å long. Along it we bounded
the depth from the opening to the floor and the distance between
opposing walls at half that depth. Values below are in Å at a
probe radius of 1.25 Å, with bounds rounded outwards.

| Open trench | Depth | Width | What we can conclude |
| --- | ---: | ---: | --- |
| Shallow | 2.50–2.69 | 5.00–6.10 | Wider than deep along the strip |
| Deep | 10.00–10.19 | 5.00–6.10 | Deeper than wide along the strip |
| Boundary | 5.31–5.50 | 5.00–6.32 | These bounds overlap |

On the boundary model at **0.9375 Å**, the depth and width at
the midpoint are both exactly **5.625 Å**. Neither strict order
can describe the entire strip. On the two deep models the walls
at half depth are the same. Even a clear depth ordering there
cannot tell us whether the rim will trap the probe.

### What if the route is inferred?

The second analysis starts from the physical opening of the
captured component. For a single planar opening it takes a
section half a probe radius below the top. It follows a longest
shortest path on the internal edges of that section and measures
depth and width on its projection. The route selector gets
neither the supplied axis nor the intended shape.

```{figure} courses.png
:alt: Two plan views at the same scale. Both inferred routes approach opposite corners. The shallow route has orange end segments and a short transverse step. The deep route is blue throughout.

Top views at 1.25 Å. Grey covers positions excluded by the atoms
at the section height. The dashed line shows the supplied course.
Colors give the local ordering of width and depth on each segment,
before testing the length of a continuous run.
```

**A turn can change what we measure as width.** In the shallow
trench a short sideways step near $x=2.8125$ Å turns the transverse
measurement along the length of the trench. This step contributes
the largest upper bound on width in the central run at every
radius. The two end spans remain unresolved.

The [local test](../wet_morphology_controls/local_shape_and_closure.md)
requires the lower bound on run length to exceed the largest
upper bound on width. The table follows the shallow model, with
values rounded to the nearest 0.001 Å after the comparison.

| Probe (Å) | Length lower bound (Å) | Width upper bound at step (Å) | Largest other width upper bound (Å) | Supported central run |
| ---: | ---: | ---: | ---: | --- |
| 0.9375 | 10.690 | 11.211 | 8.119 | Unresolved |
| 1.25 | 10.898 | 10.750 | 6.383 | Groove candidate |
| 1.5625 | 9.792 | 10.192 | 5.305 | Unresolved |

The entire inferred route remains unresolved in the shallow and
boundary models at all three radii. In the deep trench the complete
11.469 Å route supports a cleft candidate each time. At the smallest
probe the slotted model also has a cleft-like run along its full
9.792 Å route, **and** the same interior becomes enclosed at a
larger radius. With six openings or none, the one-opening analysis
does not select a course.

These results describe a measured path. In the three plain models
`Topography` returns `Pocket` and `Mouth` at all three radii.
The slotted model's `Channel` records communication among six
openings on the **same** face. That label alone says nothing
about a passage to the opposite face. Assigning a whole shape
requires checking where the course represents the walls and what
lies outside its measured extent.

### Measuring across a longer stretch of the route

We estimated the direction at each short span from a secant along
its neighboring path. We used three window sizes and kept the
spans and depths fixed. The left and right wall checks include
the sideways offset of the original span. A sideways step can
therefore contribute a width observation with zero forward length.

| Probe (Å) | Original central run (Å) | 1 probe radius (Å) | 2 probe radii (Å) | 4 probe radii (Å) |
| ---: | ---: | ---: | ---: | ---: |
| 0.9375 | Unresolved | 10.347 | 10.050 | 9.813 |
| 1.25 | 10.898 | 10.337 | 9.992 | 8.952 |
| 1.5625 | Unresolved | 8.997 | 8.731 | 8.249 |

The new columns give the supported shallow groove length after
projection. Both ends still contain unresolved spans. In the
[bent groove](../curved_groove/recovered_bends.md) the beginning
and end still follow different directions at every scale. At
1.5625 Å the largest window crosses obstacles on two spans of the
deep trench. Both spans lose their direction estimate and the
remaining pieces are too short to support a cleft run at that
scale. The two shorter windows retain a central cleft. The
width-depth equality control gives no supported run at any scale.
The [unequal-arm bend](../bent_trench_width/index.md) tests how
the same windows follow a turn where the shape itself changes.

## How far below the windows must the probe go?

The [open U-shaped channel](../open_u_channel/index.md) also has
distinct mouths on its upper face. The orientation of the mouths
alone cannot distinguish its two arms from the windows along the
slot. We measured how far below that face a probe has to move to
connect openings inside each object, at the captured radius.

| Case | Probe radius (Å) | Openings on upper face | Descent needed to connect |
| --- | ---: | ---: | --- |
| Slotted trench | 1.25 | 6 | At most 0.3125 Å for every pair |
| Open U | 1.4 | 2 | About 5.9169 Å, bounded by independent cuts |

In the slot, a short descent, a horizontal segment and a short
ascent link all 15 pairs. All 15 straight segments in the roof
plane touch the rim and fail the strict clearance test. In the U,
the corresponding upper band stays divided by a wall. Its two
arms first meet deeper inside the hull. The upper bound in the
slot comes from a constructed route. The interval in the U has
both a connected and a separated endpoint.

## Inspect a detour in Topography

Use the strict capture of the slotted model at 1.25 Å. Resolve
the parent from the starting point. The example uses nm.

```python
from topomt import pyunitwizard as puw

start = [0, 0, 1.0625]
profile = topography.get_probe_access_profile(puw.quantity(start, 'nm'))
sample = profile['samples'][0]
print(sample['access'], len(sample['openings']))

for x in (0, 0.09375):
    path = [start]
    if x:
        path.append([x, 0, start[2]])
    path.append([x, 0, 1.25])
    route = topography.get_feature_route_clearance(
        sample['feature_id'], puw.quantity(path, 'nm')
    )
    print(route['status'], route['reason'])
```

The starting point is `open` and reaches six openings. The first
route returns `unavailable` with reason `blocked_route`. The second
returns `measured`. Its capacity bounds include the limiting probe
radius of about 1.4200 Å. Each of the six offset paths ends at a
different opening, verified against the independent geometry.

## Geometry

Use units of $h=2.5$ Å and atoms of radius $h/2$. The site
coordinates are $x=3i/4$ with integer $i$ from −4 through 4,
and $y$ from −2 through 2 in unit steps. Keep the complete
floor at zero. At each higher level keep the four sides
$x=\pm3$ and $y=\pm2$. Atom numbers start at zero in increasing
$(x,y,z)$ order.

| Model | Levels above the floor | Additional sites | Atoms |
| --- | --- | --- | ---: |
| Shallow | 1, 2 | None | 93 |
| Deep | 1, 2, 3, 4, 5 | None | 165 |
| Boundary | 1, 2, 25/8 | None | 117 |
| Slot | 1, 2, 3, 4, 5 | Both rows at $y=\pm1$ on the top | 179 |

For each height $H$, start at $(0,0,H-3/4)$. Try a direct exit
above the starting point. Also try moving horizontally first to
$x=\pm 3/8,\pm 9/8,\pm 15/8$ and then rising to the top.

### Why the slot closes

The floor and the outer walls are completely covered by the
expanded atom spheres at all three radii. In the top plane the
greatest distance from a point to its nearest atom is
$h\sqrt{1+(3/8)^2}$. The point at $x=3/8$, $y=0$ attains it,
and the route beneath it is clear up to the limiting radius.
Subtract the atom radius to get the escape limit

$$
r_\mathrm{escape}=h\left(\frac{\sqrt{73}}8-\frac12\right).
$$

The probe can leave strictly below that radius. At equality the
last passage closes. At 1.25 Å contact divides the opening at every
lip site along the slot. The end walls block the outermost interval
on each side, leaving six windows.

In both tall models the box $|x|\le 1.5$, $|y|\le 0.5$ and
$1.5\le z\le3.5$ remains clear throughout. This guarantees at least
93.75 Å³ of space for the center even after the slot closes.

## Evidence and reproduction

The independent validator checks the entire box at each radius,
including the identity of every accessible part of the hull. The
bound on each volume has width at most $10^{-9}$ nm³. The replays
compare strict Python and Rust with the same SciPy/Qhull inputs,
shared faces, positive-area dry adjacency, one worker and a zero
size filter. Each file covers all three probe radii. Both backends matched the
reference partitions and volume bounds. Each checked 1,187 wet node
witnesses, 102 hull patch witnesses and 84 route decisions. The
wet and dry graph signatures agreed across backends.

| Model | Independent geometry | DFND and public queries |
| --- | --- | --- |
| Shallow | {download}`Reference <shallow_reference_v1.json.gz>` | {download}`Replay <shallow_v1.json.gz>` |
| Deep | {download}`Reference <deep_reference_v1.json.gz>` | {download}`Replay <deep_v1.json.gz>` |
| Boundary | {download}`Reference <boundary_reference_v1.json.gz>` | {download}`Replay <boundary_v1.json.gz>` |
| Slot | {download}`Reference <slot_reference_v1.json.gz>` | {download}`Replay <slot_v1.json.gz>` |

The {download}`course and window replay <course_review_v1.json.gz>`
includes the direction, bounds and unresolved spans at every scale,
the bent and folded controls, and the same-face window comparison.
Run `python -m devtools.benchlab.trench_course_review "$out/course_review_v1.json.gz"`
to reproduce it from the tracked inputs.

Use a fresh directory `$out` and the strict release library
`$dfn_clip` in a development checkout. The replay reads the frozen
references. The figure uses the verified measurements.

```bash
for case in shallow deep boundary slot; do
    python -m devtools.benchlab.slotted_trench_reference "$case" "$out/$case-reference.json.gz"
    python -m devtools.benchlab.slotted_trench "$case" "$out/$case-replay.json.gz" \
        --rust-library "$dfn_clip"
done
python -m devtools.benchlab.plot_slotted_trench "$out/slot.png" --courses "$out/courses.png"
```
