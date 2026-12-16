# Predicting the first connection from the top

**Pre-run protocol, 16 December 2026.** Follow the
[arm accounting experiment](arm_protocol.md) with its split heights
withheld from the search. Use the unchanged U and its four-site deletion.
The previous experiment already supplies the answer for comparison.
This is a test of recovering a known transition from the geometry.

## What the search may use

Use the complete atomic centers, radii, probe and convex center hull.
Specify the upper rectangular supporting face and select its two free
parts. On each part choose a free power-cell vertex maximizing minimum
power on that face, breaking ties by coordinates. Match each anchor to
a distinct original opening of the same strict DFN component. Keep the
other boundary patches available to the probe inside the hull. Never
connect through the exterior.

The search receives no path, arm centers, dividing plane between arms,
row positions, split or window heights, reference profiles or public
feature names. Use identical search rules and budgets on both models.
The anchor rule defines one point per opening for this experiment.
It does not select a generally optimal path.

## Question and evidence

At a floor height $t$, retain all free points with $z\geq t$.
Lower the floor from the supporting face to the bottom of the hull.
A path that exists at one height survives every lower floor. At each
step, test the same pair of anchors. Bisect the full height range for
at most 48 steps until the connected floor and the higher disconnected
floor differ by at most $10^{-9}$ nm. On exhaustion return the wider
interval with an explicit unresolved status.

* A descent from both anchors to the floor and a straight segment
  between the projections suffice if every full segment is free.
* On the horizontal axis of greatest anchor separation, try a vertical
  plane halfway between the anchors. Complete coverage by expanded
  atoms from the floor to the top proves separation. Keep equality
  blocked. A gap anywhere on this plane makes this test inconclusive.
* When neither proof succeeds, restrict the spatial power cells to
  the entire slab and test connectivity. Never infer separation
  from a failed route or infer passage from a hole in one barrier.
  Replay both endpoints with the spatial method and an independent
  3D topology certificate for each clipped domain, retaining all atoms.

## Expectations and counterexamples

Expect both U models to yield the same split within the requested
width. Only after both brackets are fixed, compare them to the
earlier horizontal row threshold. Check the tracked endpoints,
the original public parent and its full set of mouths.

Separately, put two expanded balls of radius $5/16$ nm at $(0,0,1)$
and $(0,0,1/4)$ in the box $[-1,1]\times[-1/4,1/4]\times[0,1]$ nm.
Start at $(\pm1/2,0,1)$. The top ball closes the entire separating
plane down to $z=13/16$ including tangency. Just below that level,
passage is possible near a side while the straight floor crossing at
$y=0$ is blocked. At $z=1/4$ the second ball blocks the floor itself
while a route at $z=5/8$ still connects the anchors inside the slab.
Shift the top ball sideways along $x$ to test a separating wall that
the midpoint plane misses.

The result describes a pair of exits and one choice of sweep direction.
It cannot by itself locate a general fork or assign a junction volume.
