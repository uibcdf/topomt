# One chamber reached through two unequal necks

A probe can enter either end of this channel at every radius in the study.
Which end first leads into the central chamber as the probe shrinks? Can it
reach the half of the chamber closest to the other entrance?

## Geometry and prediction

Four square rings give the {download}`sixteen-ball model <input_v1.json>`.
The two end rings form the mouths at $x=\pm6.5625$ Å. The interior rings
form the necks at $x=\pm2.8125$ Å. Each ring has corners at
$y,z=\pm s$, with $s=3.75$ Å. From left to right, the four atomic radii
are 2.5, 2.96875, 3.4375 and 2.5 Å. The eight terminal atoms occupy
the corners of the center hull. All paths stay inside that box. A probe
touching an expanded-ball boundary has zero clearance and cannot pass.

In a plane at fixed $x$, the nearest squared center distance to ring $i$
is $(x-x_i)^2+(s-|y|)^2+(s-|z|)^2$. Moving straight toward the axis can
only increase this distance for each ring. Thus every free position can
reach the axis, and a fully covered axial cross-section separates the two
sides. At a neck plane the axis is the last position to close. The limiting
radius there is $\sqrt{2}s-R_i$. The other rings leave positive clearance
there at the respective threshold. The left neck therefore admits probes
below **2.33455 Å**, the right below **1.86580 Å**. The common mouth
threshold is **2.80330 Å**. These are three different cross-sections.

On a lateral face between rings separated by $d$, every point is within
$\sqrt{s^2+(d/2)^2}$ of a corner of one of those rings. For each of the
three gaps this distance is smaller than the smaller adjacent atomic
radius plus the smallest test probe. This rules out side exits. Along
the axis each ring can block only a single interval centered on its own
plane. There is a fixed free witness in each of the four sections down
to the smallest probe.

## What each entrance should reach

Split the hull at the two neck planes and at $x=0$. The four sections are
the left vestibule, the left and right halves of the chamber, and the right
vestibule. Each extends across the full $y,z$ range. Count positions of the
probe center in the chosen section. Its route may cross the other sections.

| Probe (Å), decreasing | Free regions | Reachable from the left end | Reachable from the right end |
| ---: | ---: | --- | --- |
| 2.36 | 3 | Left vestibule | Right vestibule |
| 2.32 | 2 | Left vestibule and both chamber halves | Right vestibule |
| 1.88 | 2 | Left vestibule and both chamber halves | Right vestibule |
| 1.84 | 1 | All four sections | All four sections |

The two chamber halves acquire a route to a given entrance together.
The two entrances acquire that route at different radii. Each vestibule
already reaches its own end at the largest probe, which gives a one-sided
bound for that particular question. The two openings on the hull must stay
distinct even at the smallest probe.

For each section require a strictly positive habitable volume and a checked
relative interval width of at most $2^{-24}$. Compare DFND's entrance-specific
volume against the independent fit volume of the section if it has a route,
and against zero otherwise. Check connectivity using the full hull every time.
The absolute volume of newly reachable space can include both newly fitting
positions and positions that already fitted and gained a route.
