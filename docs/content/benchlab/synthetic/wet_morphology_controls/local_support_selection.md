# Selecting local support from a DFND result

The [fixed-strip controls](index.md) use the known construction to
declare where to compare depth and width. This study chooses routes
from the captured probe space without using those strips or the
construction course. It then tests which portions of the routes
have certified paired walls and whether a fixed volume remains
enclosed across an interval of probe radii.

## Choose an interior course

In each of the five atom-box controls and both bent cuts, start
with the physical opening of the strict `Pocket`. Inset its plane
by half a probe radius and by two probe radii. On each section,
construct the free power-cell edges and select the shortest path
between the two vertices with the greatest graph distance.
The probe radius is 1.4 Å in this experiment. The path qualifies
after the public clearance query verifies that it stays in its
original feature. Keep an unresolved record when the proposal
produces no connected course. For the bends, score agreement
against the construction only after selecting the paths.

Both depths produce an admissible route in each of the seven
planar tests. At half a probe radius, both bends cover at least
97.4% of each construction leg within one probe radius. At
two probe radii, the deep bend retains this coverage and the
shallow bend covers only 9.4–15.7% across its legs. The shallow
route still clears the atoms. A clearance check establishes that
a route can be followed. Coverage establishes how well that
route describes the surrounding shape.

## Transfer a course into an oblique or folded opening

At the [corner cavity](../edge_cavity/folded_frames.md), use the
longest verified chord among the free patch witnesses on the
oblique opening. On the three-plane opening, reuse the versioned
surface course through both folds. Pull both courses toward the
centroid of the atomic-center hull. An all-atom lower bound on
clearance of the original path and an upper bound on displacement
certify the **whole sweep**, including points between vertices
and between depths. Convexity keeps the sweep in the hull. The
resulting course lies strictly inside and still belongs to the
same public `Pocket`. This interior transfer can certify a small
displacement near a tight opening.

Each edge uses the normal of its carrier plane and its own
tangent to construct a transverse direction. On a shared carrier
edge, evaluate both incident normals. Use intersection to certify
wall pairing in both directions and union to bound wall pairing
in either direction. Neither direction supplies paired walls
along the two folds at the tested reaches. These short insets
qualify the local route near the mouth. An edge with no carrier
remains unresolved. Readback
from a trusted local snapshot preserves the route clearance,
limiting source atoms and original `Pocket` and `Mouth` supports
under a different unit policy.

## Measure continuous facing-wall support

Send rays to both sides of every point along each course edge,
up to two or four probe radii. Clip the symmetric reach by the
convex hull over the whole edge. For each expanded atom, bound
the interval of course parameters whose ray hits the ball.
Intersect the unions from both sides. This gives a lower and
upper bound on paired-wall support for the entire edge. The
longest continuous run joins consecutive edge intervals only
when both reach their common endpoint. Record both the total
length and the longest run so that scattered contact does not
appear to be a single continuous bank.

| Cut | Longest paired run at reach $2r$ (Å) | Longest paired run at reach $4r$ (Å) |
| --- | ---: | ---: |
| Wide | 0.56 | 3.0 |
| Narrow | 0.56 | 29.4 |
| Compact | 0.56 | 4.4 |
| Stepped floor | 0.56 | 29.3 |
| Transitional | 0.56 | 29.4 |

These values use the shallower section. At two probe radii below
the mouth, the stepped-floor run at reach $4r$ is 15.51 Å.
The run measures the extent of facing walls along the selected
course. Narrow and transitional cuts have the same long run,
although the fixed-strip depth and width measurements remain
unresolved in the transitional control. The quantities describe
different aspects of the geometry. Transfer to a general local
shape criterion still needs width, depth and independently checked
coverage of the available support.

The [local shape follow-up](local_shape_and_closure.md) measures
depth and width on the saved routes and independently certifies
local closure in a feature with an open neighbor.

## Certify enclosed volume over a continuous radius interval

The [matched wells](../matched_well_collar/index.md) have an
independent analytic hull-closure radius. At the upper end
of each tested radius interval, find a box around the fixed
interlayer witness with strict all-atom clearance. Use bisection
on its half-width while checking complete box containment and
clearance. The hull stays closed as the probe grows, and a box
which clears all atoms at the upper radius also clears them at
every smaller radius. Together these two facts certify a
positive volume that persists throughout the interval, even
if the full region containing it changes shape or splits.

| Well | Probe radius interval (Å) | Certified persistent box (Å³) | Lower bound relative to the original fitting volume |
| --- | ---: | ---: | ---: |
| Uniform | 1.2500–1.3672 | 0.01886 | 0.399% |
| Collared | 1.09375–1.21094 | 0.12643 | 3.20% |
| Uniform | 1.2500–1.5234 | 0.00003361 | 0.000711% |
| Collared | 1.09375–1.5234 | 0.00003361 | 0.000850% |

The displayed radii and volumes are rounded. The receipt stores
the exact bounds of each box and interval. Each percentage
divides the certified box volume by the upper bound on the
initial `Pocket` volume. The shorter intervals certify much
larger fixed volumes. The public anchor query sees `Pocket`
before closure, `Void` at closure and at two further radii,
then exclusion after the anchor stops fitting. The per-query
keys identify those findings at their own radii.

## Reproduce the study

Run from the TopoMT repository root. The analysis uses one worker
with SciPy/Qhull and the strict Python backend.

```bash
python -m devtools.benchlab.wet_support_selection /tmp/support_selection_v1.json.gz
```

The {download}`support-selection receipt <support_selection_v1.json.gz>`
includes the inferred paths, the wall intervals and the exact
boxes, public capture keys and sampled access states.
