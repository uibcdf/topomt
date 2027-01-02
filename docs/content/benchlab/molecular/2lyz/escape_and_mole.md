# How large a probe can escape from each inner mouth?

The [lysozyme mouth study](index.md) found two interior
OpenCASTp mouth witnesses and one connected DFND opening at
1.4 Å. Call the two fixed positions **A** and **B** in the
original order. Keep the 1,001 heavy protein atoms, MolSysMT
van der Waals radii, first frame and nonperiodic geometry from
the [matched panel](../static_comparison.md).

## Check the route and the endpoint separately

An atom can limit a probe anywhere along a segment. For each
atom we measure the distance to the closest point of the
whole segment and subtract its atomic radius. The smallest
clearance gives the limit of that polyline. The widest
possible escape has at least that clearance when the route
reaches a supporting hull face. Moving further along the
outward normal increases the distance to all atom centers.

The fixed starting point supplies an upper bound on every
possible escape. We use it together with the best independently
checked path. The exact all-atom interval is separate from the
finite set of DFND probe sizes run below. The successful
1.4 Å paths keep their original witness positions and
opening attribution.

| Site | Verified escape limit (Å) | Nearby DFND cuts |
| --- | ---: | --- |
| A | 1.974557–1.974558 | Open at 1.9745 Å and excluded at 1.9746 Å |
| B | 1.428154–1.428155 | Open at 1.4281 Å and excluded at 1.4282 Å |

For A, the three-segment path found using the 1.65 Å capture
supports this lower bound. Its endpoint lies on hull triangle
(368, 478, 555). B keeps its two-segment route from the
original capture. In both cases the independent lower bound
and the local fit upper bound give the same interval at the
reported precision. Larger probes eventually lose fit at
the anchors.

## Ask MOLE the same question in stages

The comparison executes the original local MOLE binary
2.5.26.10.26. The submitted coordinates and atom labels match
the selected 2LYZ rows. MOLE applies its own preparation,
atomic radius and tunnel search definitions. Its surface
probe and bottleneck settings serve distinct operations.

Give MOLE each fixed origin with search radii of 2, 5 and
16 Å. Then lower the minimum depth criteria at the 5 Å
search radius as a separate sensitivity check. Inspect the
actual starting position and any generated tunnels. The
original XML interface also lets us request a straight axis
or a network path between two points. These runs retain
any displacement to the candidate endpoints. The straight
axis is a control because the all-atom chord is blocked at
1.4 Å in the common steric model.

When MOLE returns a profile, keep its three original sampled
radius fields. Recompute clearance at each sample, over the
whole reported polyline, and over the connectors back to the
fixed start and chosen hull exit. A report on a moved
origin may describe a nearby route. The full connected path
test establishes whether it answers the fixed-start question.

### What the original execution returned

The 2 and 5 Å searches supplied no origin at either anchor.
At 16 Å the engine selects the same remote origin for both
requests, with displacements of 14.13 and 14.67 Å, and returns
no tunnel. The explicit network query between A and B snaps
the endpoints by 0.81 and 0.95 Å and completes with no profile.
The network request to the common hull point snaps that
endpoint by 2.47 Å and also completes empty.

Relaxing only the two depth constraints produces one
27-sample MOLE profile from a moved origin for A. Its
smallest original sampled `Radius` is 1.398 Å. Its first
and last samples lie 3.29 and 3.58 Å from the requested A
and the common hull point respectively. The same published
polyline limits a sphere to 1.307671–1.307672 Å on the common
DFND atomic model. Inserting the two straight connectors
gives a limit of 1.306611–1.306612 Å for that specific joined
path. Other connections to the MOLE profile could describe
different routes.

## Data and replay

- {download}`DFND sweep and certified paths <escape_v1.json>`
- {download}`Original MOLE comparison <mole_comparison_v1.json>`
- {download}`Original configurations, outputs and input SHA-256 manifest <mole_original_v1.zip>`

With the strict Rust companion installed, run the commands
below from the TopoMT checkout. The second command reads the
provider archive and recomputes the matched clearance measurements
with the stock clipper and the frozen input.

```bash
python -m devtools.benchlab.lysozyme_escape
python -m devtools.benchlab.lysozyme_mole
```
