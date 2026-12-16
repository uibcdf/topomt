# How far must a probe move out of a section to escape?

**16 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180) ·
[protocol](u_departure_protocol.md) · [record](../evidence/dfnd_u_departure_v1.json.gz)**

At the same height of 7.5 Å, the probe in the right arm of the
[window U](u_sections.md) can leave through the side window immediately
along a horizontal line. From the left arm it must first descend by
more than the threshold of about 1.417 Å. Both points are in the same
channel. A path may turn. The two terminal mouths remain distinct
from the window throughout this experiment.

![The two arms and side window in horizontal sections.](../evidence/dfnd_u_sections_v1.png)

## The quantity

Hold the point $p$, nonzero normal $n$ and physical opening $O$
fixed. Among paths from the point to their first hull crossing in $O$,
minimize the greatest perpendicular distance from the plane,

$$
D(p,n,O)=\inf_\gamma \max_{x\in\gamma}
\frac{|(x-p)\cdot n|}{\|n\|}.
$$

This is a half-width. It measures how far sideways travel must depart
from the chosen plane, even if the path is long. Reaching a terminal
and reaching a lateral exit answer different questions for a route.
Neither artificial face of the slab supplies an opening. A center must
remain strictly clear of the closed expanded atoms. Equality at the
slab boundary is allowed.

## Results for a 1.4 Å probe

Numbers are in Å, rounded. An asterisk marks an **unattained** infimum.
At exactly that value the probe would touch an obstacle. Every slightly
larger half-width admits a path. The two grouped rows each represent
two calculations from different stations.

| Arm | Height | Slope | Left terminal | Right terminal | Side window |
| --- | ---: | ---: | ---: | ---: | ---: |
| Each | 5.5 | 0 | 6.5 | 6.5 | 0.416916\* |
| Each | 6 | 0 | 6 | 6 | 0 |
| Left | 7.5 | 0 | 4.5 | 4.5 | 1.416916\* |
| Right | 7.5 | 0 | 4.5 | 4.5 | 0 |
| Left | 5.5 | 1/16 | 6.388592\* | 5.827187\* | 0 |
| Left | 5.5 | 1/4 | 5.921972\* | 3.739151\* | 0.612828\* |

All 24 brackets contain the predicted threshold. Sixteen thresholds
are attained. The widest bracket is below $3.493\times10^{-9}$ Å
for the fixed binary64 inputs. This bounds numerical search error.
It says nothing about the physical accuracy of the atomic coordinates.
The example also illustrates the [orientation dependence](u_tilt.md).
The smallest departure to a side exit at one point ranges from zero
to over 0.61 Å across three choices of plane.

## How the independent predictions work

Use Å for this explanation. Write $h=\sqrt{3.28^2-1.5^2}$. The
[whole-width barriers](u_section_protocol.md#predictions-independent-of-the-measured-graph)
force the window crossing above $3+h$. The left station must also cross
the central row below $9-h$. A path on the midline at height 6 can
connect the arms. The top exits lie at 12. Thus the terminal cost
of $12-z$ is attainable at each horizontal station. For the side
exit the strict inequalities explain the three open horizontal bounds.

For slope $m>0$, let $t=z-5.5-m(x+4.5)$ and $s=\sqrt{1+m^2}$.
Departure is $|t|/s$. At the two top mouths the rightmost free
coordinates approach $-h$ and $9-h$ from below. Substitution at
height 12 gives the lower bounds. A path across at 6 and then straight
up approaches each. For slope 1/16 a straight section path reaches the
window. At 1/4 a tangent to the central row gives the threshold

$$
D=h-\frac{3.5-4.5m}{s}.
$$

At $x=hm/s$ the lower slab face touches the midline exclusion disk
and the upper face is still below the row center. The paired rows
cover the complete transverse width there. Move slightly farther down
and a parallel segment reaches the window. The [analytic check](../../devtools/benchlab/u_departure_reference.py)
bounds the roots and checks actual approach paths against all 100 atoms.

## What the replay checks

1. Receive the [tilt record](u_tilt.md#reproduction) on both strict
   backends. Compare graphs, public owners, opening IDs, mouth IDs and
   patches on the same mesh. CHA-1 keeps MOU-1, MOU-2 and MOU-3.
2. The [experimental calculation](../../devtools/benchlab/slab_exits.py)
   reuses the clipped power cells. It restricts them to the requested
   slab and joins free vertices along clear edges. A radial segment on
   the original hull transfers an opening ID. Only paths in the slab
   can establish connectivity. At zero width use planar connectivity.
   Convexity allows a path with earlier hull contacts to be displaced
   slightly towards the interior station before the endpoint. A compact
   free path has positive clearance, so this can preserve clearance and
   the final opening while staying in the slab.
3. The [search](../../devtools/benchlab/u_departure_study.py) bisects
   monotone reachability to each opening without seeding the predictions.
   Five plane groups needed 328 evaluations. The [second construction](../../devtools/benchlab/slab_reference.py)
   restricts the verified 3D skeleton and adds connectivity on both
   caps. It checks every connected part, opening and station assignment
   on 27 distinct cuts covering bracket endpoints, zero and the exact
   horizontal terminal thresholds. Both constructions use power geometry.
   The wall and path arguments above give a separate geometric check.
4. The independent 3D partition contains one region and three physical
   openings. The replay checks 89 node witnesses, six hull witnesses
   and the mouth reached by each approach path. The [tests](../../tests/test_u_departure.py)
   include a tangency where zero width disconnects a section yet every
   positive width permits passage. Bisection alone cannot certify
   attainment.

## Cost and reproduction

The protocol and predictions are at `cbdb05a` and the measurements
at `26de10b`. Use the [bounded one-worker setup](square_window_passage.md#evidence-and-reproducibility)
with the Rust companion and an empty task directory `T`. The archive SHA-256
is `2d3953df80fab76bca1218873ed89d4739b150a5baac7a452bde36e22af86255`.

```bash
python -m devtools.benchlab.u_departure_study "$T/depart.json.gz"
python -m pytest --receptor=llm tests/test_u_departure.py
```

One run on Ixtlilton with Python 3.14.10 and SciPy 1.18.1 took 34.55 s,
peaking at 177,988 KiB RSS. Receiving DFND and Topography took 0.811 s
with Rust first and 1.175 s with Python. Reusing power cells for the
additional study cost 0.197 s to prepare and 3.656 s to search in Python.
The analytic checks and full certificate took 23.914 s, followed by
2.494 s to check selected slabs. These are single-run observations.
Keep the search in BenchLab. A single predeclared half-width can answer
a specific accessibility question without finding a threshold. See the
[confinement review](confinement_and_percolation_review.md) for the
lower-cost alternative and its limits.
