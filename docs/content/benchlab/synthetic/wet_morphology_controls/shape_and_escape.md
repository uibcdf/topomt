# Does a cleft trap a probe?

At 1.4 Å the stepped floor gives one `Pocket` and one `Mouth`.
Follow the opening from its shallow end towards the step. The
[local measurements](parent_shape_observations.md) suggest a groove
on one stretch and a cleft on another. Between them is a gap where
the shape is uncertain. Can a larger probe fit inside the cleft
and lose every route out?

**Yes, at some positions.** A 4.58 Å probe fits in four short
intervals of the deep line, each in a different closed cavity.
The transitional cut gives **the same four intervals** on the same
line, even though its local shape is unresolved. The full systems
have different numbers of cavities.

```{figure} shape_and_escape.png
:alt: Four peaks in the local fit limit rise above the hull limit. At 4.625 angstroms the line is excluded, with four void centers just below and three farther down on the step.

On the left, each rust-colored patch shows the radii that fit
at that position but cannot reach the exterior. The dotted line
selects the 4.625 Å probe for the right panel. There, the dashed
line marks the original positions in space. Each dot locates one
void in the stepped floor.
Dot size carries no volume information.
```

## Try a different way out

Keep the starting point fixed. Compare how large a probe can travel
straight up, how large a probe can escape along the best available
path, and how large a probe can fit at the start. All limits are
rounded in Å. A probe must be **strictly smaller** than a limit to
pass its test.

| Start on the original course | Straight up | Best escape | Fit |
| --- | ---: | ---: | ---: |
| Shallow step, groove candidate | 3.88575 | 3.92809 | 3.92809 |
| Gap on the step | 4.37000 | 4.40908 | 4.40908 |
| Deep column, cleft candidate | 4.37000 | 4.40908 | 4.40908 |
| Halfway to the next column, cleft candidate | 4.56235 | 4.56235 | 4.60027 |

At 3.90 Å the shallow start has lost its vertical path. An
inclined path still reaches the mouth. At 4.39 Å a probe at
the gap or deep column can move sideways and then up. At the
halfway position a 4.58 Å probe has room to sit and no way out.
At 4.625 Å it cannot even sit there.

For a captured parent, `Topography.get_feature_route_clearance`
measures a supplied path. `Topography.get_probe_access_profile`
asks what happens at a position. Establishing that a path is
optimal needs an upper bound on **every** alternative. Here the
coordinates supply that bound.

## Count the entrances to each feature

Each row uses a fresh strict DFND result on the complete system.
The number in parentheses counts the mouths of **one** feature.
Each void has zero mouths.

| Probe radius (Å) | Stepped floor | Transitional cut |
| ---: | --- | --- |
| 1.40 | 1 Pocket (1) | 1 Pocket (1) |
| 3.90 | 1 Pocket (1) | 1 Pocket (1) |
| 4.39 | 1 Channel (5) and 3 Pockets (1 each) | 1 Channel (8) |
| 4.55 | 1 Channel (4) and 4 Pockets (1 each) | 1 Channel (8) |
| 4.58 | 7 Voids | 8 Voids |
| 4.625 | 7 Voids | 8 Voids |
| 4.75 | No free center | No free center |

At 4.55 Å each system has eight openings. From any of the four
midpoints the probe can reach four of them on the step and all
eight in the transition. At 4.58 Å the four midpoints occupy
separate voids in each system. At 4.625 Å the whole 12.50 Å line
is excluded, yet all the void centers remain free. **Losing the
line would be a poor test for losing the cavity.**

## How much of the course admits trapping?

The lattice spacing is $P=3.125$ Å, the atomic radius is
$R=1.88$ Å, the top plane is $H=5P$ and $d=0.70$ Å. Follow
$z=H-d$. The shallow line runs from $-4P$ to $-P/2$ at $y=d$.
It covers 10.9375 Å of the 14.42 Å groove candidate. The center
line runs from $0$ to $4P$ at $y=0$ on both systems. On the
step that includes 0.70 Å of unresolved course followed by the
entire 11.80 Å cleft candidate.

Let $u$ be the distance from $x$ to the closest multiple of $P$.
The nearest upper bank atom at $y=2P$ limits the vertical path
and the local fit. Their radius limits are

$$
V=\sqrt{(2P-y)^2+u^2}-R,\qquad
F=\sqrt{(2P-y)^2+d^2+u^2}-R .
$$

The calculation checks every atom along the whole line. After
subtracting $u^2$, each squared distance is affine in $x$ on a
half cell. For a vertical or inclined segment at fixed $x$, the
closest point in the transverse plane is independent of $x$.
Checking the two ends of each half cell therefore bounds its
interior as well.

On the shallow line, the inclined segment to $(x,0,H)$ reaches
the fit limit. Every probe that fits can escape. On the center
line, the filled banks bound all exits through the hull by

$$
G=\sqrt{4P^2+(P/2)^2}-R.
$$

Move towards the nearest half pitch, increasing $u$, then go
straight up. The first part can only improve fit and the second
attains $G$, about 4.56235 Å. Hence the best escape limit is $E=\min(F,G)$.
The probe is enclosed exactly when $E\le r<F$.

* Some radius traps a center where $u^2>P^2/4-d^2$. Across the
  four periods the total length is
  $4(P-2\sqrt{P^2/4-d^2})\simeq 1.32458$ Å.
* At 4.58 Å the condition becomes $u^2>(R+r)^2-4P^2-d^2$.
  The four intervals total **0.69058 Å**. Each extends about
  0.08632 Å either side of its midpoint. Offsets of 0.05 Å
  stay in the same void and offsets of 0.15 Å lose fit.

All four intervals fall inside the proposed cleft span on the
step. The maximum excess of fit over escape on the line is only
0.03792 Å. These are lengths and radius differences on ideal
lattices. The measurements establish neither trapped volume nor
ligand affinity. Keep the original shape, the access observation
and the registered parent distinct.

## Check the whole system independently

The [first predictions](shape_and_escape_protocol.md) and
[separating planes](shape_separators_protocol.md) required at
least four voids. After the first Python result gave seven on the
step, the [column proof](shape_voids_protocol.md) accounted for
three more in the row below. It predicted eight on the transition
before that run. At about 4.74913 Å the last free centers disappear.
The replay matches each predicted center to its wet component
and registered `Void` at each radius.

An independent power-cell calculation also verifies the complete
finite connectivity and the owner of each exterior patch at all
14 cuts. DFND uses all 708 atoms on the step and 711 in the
transition. To stay within the validator's 256-atom limit, only
the independent calculation reduces the model.

1. In units of $P$, retain $|x|\le6-m$, $|y|\le2-m$ and
   $1+m\le z\le5$. Use $m=1/2$ at 1.40 Å and $13/8$ at the
   other tested radii. Complete lattice sheets cover the removed
   sides, floor and new boundaries. The nearest sheet is at most
   $m$ away, with transverse offsets at most $1/2$ each. The
   squared expanded radius exceeds $m^2+1/2$ in these units.
   Every free exit stays on the original top plane.
2. Drop a ball if it misses this box or if a neighboring equal
   ball is at least as close everywhere in the box. Following
   such a neighbor strictly decreases distance to the box center.
   The reduced models retain 134 and 117 atoms at 1.40 Å, then
   60 and 69 atoms, respectively.
3. Verify a complete topology certificate. Locate the fixed
   positions, the void centers and, on open cuts, eight possible
   exits halfway between columns at $y=0,z=H$. Match each
   independent region and exterior patch to its public owner by
   position. Require full coverage and one-to-one assignments,
   even when several positions share a mouth.

## Reproduce the comparisons

Run from the source checkout with `dfn_clip` pointing to the
compiled strict Rust companion. Use a fresh directory. Each stage
checks the frozen inputs from this study. The replay uses one
SciPy/Qhull mesh per system and one worker. Python and Rust agree
on the wet and dry graph fingerprints, feature counts, positions,
route limits and limiting atoms. The public reads preserve the
registered records.

```bash
out=$(mktemp -d)
python -m devtools.benchlab.shape_escape_reference "$out/reference.json.gz"
for case in stepped_floor transition; do
    python -m devtools.benchlab.shape_escape_replay "$out/$case.json.gz" \
        --case "$case" --rust-library "$dfn_clip"
    python -m devtools.benchlab.shape_escape_topology "$out/topology_$case.json.gz" \
        --case "$case"
done
python -m devtools.benchlab.plot_shape_escape "$out/shape_and_escape.png"
```

The {download}`reference <shape_escape_reference_v1.json.gz>`
stores the probe radii and anchor positions as exact rational
values with the resulting bounds. Compare the strict replays for the
{download}`step <shape_escape_stepped_floor_v1.json.gz>` and
{download}`transition <shape_escape_transition_v1.json.gz>` with
the independent assignments for the
{download}`step <shape_escape_topology_stepped_floor_v1.json.gz>`
and {download}`transition <shape_escape_topology_transition_v1.json.gz>`.

```{toctree}
:hidden:

shape_and_escape_protocol
shape_separators_protocol
shape_voids_protocol
```
