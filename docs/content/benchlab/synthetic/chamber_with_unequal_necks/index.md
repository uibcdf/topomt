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
the corners of the center hull. All paths stay inside that box. The probe
center must have strictly positive clearance from the expanded balls.

In a plane at fixed $x$, the nearest squared center distance to ring $i$
is $(x-x_i)^2+(s-|y|)^2+(s-|z|)^2$. Moving straight toward the axis can
only increase this distance for each ring. Thus every free position can
reach the axis, and a fully covered axial cross-section separates the two
sides. At a neck plane the axis is the last position to close. The limiting
radius there is $\sqrt{2}s-R_i$. The other rings leave positive clearance
there at the respective threshold. Rounded to five decimal places, the
limiting radii are **2.33455 Å** for the left neck, **1.86580 Å** for the
right neck and **2.80330 Å** for either mouth.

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

## What DFND finds

DFND finds three, two, two and one connected regions at the four radii.
It locates two separate terminal mouths every time. Between 2.36 and 2.32 Å
the left entrance gains access to **1.0261 Å³** in the chamber. Of this,
0.7850 Å³ already fitted the larger probe. Between 1.88 and 1.84 Å the right
entrance gains **8.8357 Å³**, including 7.7601 Å³ that were already reachable
from the left. At 1.84 Å either entrance leads to the same chamber volume.

```{figure} entrance_access.png
:alt: Reachable volume in the four axial sections from each entrance at four probe sizes. Both halves of the chamber first become accessible from the left at 2.32 angstroms and from the right at 1.84 angstroms.

Each row holds the probe radius fixed. The two middle columns in each panel
measure the left and right halves of the chamber. At 2.32 Å the left end
reaches both halves even though the right neck still blocks entry.
```

The {download}`standalone figure <entrance_access.png>` shows the four
sections on the same volume scale. The [system notebook](system.ipynb) plots the all-atom clearance along the
axis and explains the independent reference. The [DFND notebook](dfnd.ipynb)
compares each entrance with that reference, plots volume against radius for
a chosen section and separates the two sources of newly reachable volume.
The final cell in either notebook can repeat its calculation in a source checkout.

The {download}`reference record <reference_v1.json>` retains the complete
full-hull topology certificate identity and a checked volume certificate
identity for every slab. The {download}`DFND record <observations_v1.json>`
retains the matching model identities, numeric intervals, local mouth and
region IDs, and both entrance histories. Python and Rust agree on every
reported numerical interval. Both volume routes share the analytic triangle
integral. The axial clearance argument independently establishes which routes
exist. The control uses one static geometry and four probe sizes.

```{toctree}
:hidden:

system
dfnd
```
