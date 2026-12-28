# Can a probe escape when the straight path is blocked?

At a folded corner, a probe can leave a line, go around an obstacle
and return to the same line. Under a partial roof, even the best
straight path to the exterior fails. A turn still lets the probe
reach the original `Mouth`.

The two examples use the [same saved positions](folded_and_covered_transfer.md)
as the [parent observations](parent_shape_observations.md).
The probe radius sets the space available to its center. At a given
position, the **fit limit** is the radius at first contact. The **escape
limit** is the largest limiting radius over all paths to the exterior.
Both require strict clearance. If a path attains the fit limit at its
start, every probe that fits there can escape. A larger probe would
already overlap an atom or touch it at the start.

```{figure} fold_roof.png
:alt: At 1.58 angstroms the probe fits on two separate intervals of a line. Under the roof the fan of all possible straight exits intersects a blocked column. A path below the column leads out.

Left, a close-up of the fit limit along a line inside the corner.
Both green intervals belong to one `Pocket` at 1.58 Å. Right, an
$x,z$ projection of the roof test. All candidate straight routes
cross the red column within its blocked height range. The green
path passes below it. The two panels use different probes and scales.
```

## Two intervals in a single pocket

The [folded opening](../edge_cavity/folded_frames.md) occupies three
hull planes at 1.10 Å. Follow the longest retained part of the
course moved 1/32 of the way towards the hull centroid. Its length
in the interior is 2.771 Å. The earlier 2.860 Å measures the
corresponding span **on the original surface**.

Three source atoms limit fit along this straight line, in order
175, 171 and 203. Where the nearest atom changes, the fit limit
has two local maxima of 1.59282 and 1.58560 Å. Between them it
falls to 1.57887 Å. A probe of radius 1.58 Å fits at both peaks
and collides along the straight segment joining them.

Move each peak halfway along the outward normal to the original
carrier plane. Join the two shifted points and return to the line.
All three segments lie inside the hull. Their minimum clearance
admits probes up to a limit of 1.58560 Å. At 1.58 Å the two peaks
therefore communicate without leaving the `Pocket`. This distinction
matters when interpreting a profile along a chosen path.

| Probe radius (Å) | Free intervals on this line | What DFND registers in the whole system |
| ---: | ---: | --- |
| 1.10 | 1 | 1 Pocket with 1 Mouth |
| 1.58 | 2 | 1 Pocket with 1 Mouth |
| 1.59 | 1 | 1 Pocket with 1 Mouth |
| 1.60 | 0 | 1 Pocket with 1 Mouth |

### Why the normal exit works along the whole line

Let $p(t) = a + t v$ and let $w$ be the displacement to the
carrier, perpendicular to $v$. Every exit has the form
$p(t) + s w$ with $0 \le s \le 1$. For any atom the value of
$s$ giving the closest point on this exit is independent of
$t$, since $v \cdot w = 0$.

On a span with one nearest atom at the start, subtract its squared
distance from the squared distance to any atom at closest approach
on the exit. The two quadratic terms in $t$ cancel. The difference
is affine. Checking both ends of each span against every atom
proves that the whole exit is at least as clear as its start.
Hull convexity and the endpoint checks keep every segment inside
the hull until it reaches the carrier.

This establishes equality of fit and escape limits on the retained
line. It leaves the transverse width unresolved. The rest of the
fold needs its own measurements.

## An exit that requires a turn

In the [covered groove](../partly_covered_groove/index.md), start
near $(-8,-0.5,3.04375)$ Å, slightly above the earlier reference
station at height 3 Å. Hold this point fixed while removing the
twelve roof atoms for the open control.

| At the displaced station | With the roof | Without the roof |
| --- | --- | --- |
| Fit and escape limit (Å) | 1.43503 | 1.51329 |
| Limiting source atom | 245 | 74 |
| 1.40 Å | Open by detour | Open straight up |
| 1.44 Å | Excluded | Open straight up |
| 1.52 Å | Excluded | Excluded |

The covered path starts by moving down to the saved course.
It then follows the original detour and rises to the mouth near
$x=4$ Å. The closest approach to an atom along the entire route
occurs at the start. Thus even with the roof there is **no radius
that traps the probe at this specific station**. A single position
cannot establish how far a shape extends.

### Why every straight path fails at 1.40 Å

The [lattice cover](../partly_covered_groove/protocol.md) leaves
possible exits only on the top face at $z=6$ Å with $x>-3.5$ Å.
A straight path from the station to any such exit must cross
$x=-5$ Å. Even a line aimed at the farthest edge, $x=16$ Å,
crosses at a height of at least 3.41328 Å, rounded down.

There is a complete row of roof atoms at $x=-5$ Å. Across the
entire width a passing center is at most 1.5 Å from a row site
along $y$, to the precision shown. The distance to a roof atom
at the crossing is therefore below 3.00 Å. The required distance
exceeds $1.88+1.40=3.28$ Å. The proof uses the exact received grid
and checks the full range of $y$. A visual test in one slice would
leave possible tilted routes unchecked.

## Where do the two voids come from?

At 1.52 Å, DFND still finds one pocket and one mouth in both
models. With the roof, it also finds two voids. How can that happen
when the probe has already lost the ability to fit at the station?

The extra voids prompted a [second experiment](roof_voids_protocol.md).
Start halfway between successive roof columns, 3 Å above the floor.
Both new positions admit probes up to a fit limit of 1.79423 Å.
They are close to the original station, yet their access histories
are different.

| Position at $y=-0.5$ Å, given as $(x,z)$ in Å | Probe of 1.44 Å | Probe of 1.52 Å |
| --- | --- | --- |
| Left midpoint $(-9.5,3)$ | Open pocket | Enclosed in the first void |
| Displaced station $(-8,3.04375)$ | Excluded | Excluded |
| Right midpoint $(-6.5,3)$ | Same open pocket | Enclosed in the second void |
| Below the opening $(4,3)$ | Same open pocket | Excluded |
| On the hull $(4,6)$ | Open mouth | Open mouth |

At 1.44 Å, both midpoints connect horizontally to $(4,3)$ and
then vertically to the mouth. At 1.52 Å, the floor and roof atoms
block three entire cross sections at $x=-11,-8,-5$ Å. On each
section the nearest atom is at most $\sqrt{3^2+1.5^2}\approx3.3541$
Å away. The center needs more than $1.88+1.52=3.40$ Å. The two
midpoints lie in different compartments between these barriers.

An initial check assumed the position below the opening remained
free. Its fit limit is only 1.47410 Å because of the floor. We kept
the point as an exclusion control and checked the mouth on the hull
itself. **Access to a mouth depends on the starting position.**

The independent finite-domain validator used all 252 atoms at
1.52 Å. It found exactly three connected regions and one exterior
patch. Assigning the two midpoints and the hull point identifies
every region with a distinct DFND parent. The patch belongs to the
open parent and matches its registered `Mouth`. The other radii
in this study have position and path checks. The full enumeration
here applies only to this one covered case.

## What do the four controls tell us?

| Control | What we learn about access | What we can say about local shape |
| --- | --- | --- |
| [Stepped floor](shape_and_escape.md) | Four positions along the deep course are trapped in different voids at 4.58 Å. | A groove-like and a cleft-like stretch occur along the original opening. A short gap remains unresolved. |
| [Transitional cut](shape_and_escape.md) | The same four positions are trapped at 4.58 Å. | The measured dimensions still leave the shape unresolved. |
| Folded corner | A detour connects two free intervals on a line. | The transverse width remains unresolved. |
| Partial roof | A hidden station has an exit whenever it fits. Two nearby positions later become trapped. | The single measured station cannot establish the extent of a shape. |

When interpreting a `Pocket`, first identify which regions communicate
with the exterior at the chosen radius. Then ask where the probe fits,
whether it can get out, and what depth and width measurements cover
that same part of the feature. These controls give no unique local
shape from the number of exits, the view from one point or the onset
of trapping alone.

## Reproduce the observations

The [first protocol](fold_and_roof_protocol.md) fixes the original
positions and predictions. Ten pairs of strict Python and Rust
calculations agree on the recorded wet and dry graph checks, public
families and 42 position readings per backend. Each uses SciPy/Qhull
and one worker. The follow-up matches the independent inventory to
the Python replay.

From the repository root, set `out` to an empty scratch directory and
`dfn_clip` to the compiled Rust clipping library. The replay and plot
read the frozen inputs in this study. Write reproductions separately.

```bash
python -m devtools.benchlab.fold_roof_reference "$out/fold_roof_reference_v1.json.gz"
python -m devtools.benchlab.fold_roof_replay "$out/fold_roof_replay_v1.json.gz" \
    --rust-library "$dfn_clip"
python -m devtools.benchlab.roof_voids "$out/roof_voids_v1.json.gz"
python -m devtools.benchlab.plot_fold_roof "$out/fold_roof.png"
```

Download the {download}`geometric reference <fold_roof_reference_v1.json.gz>`,
the {download}`paired observations <fold_roof_replay_v1.json.gz>`
and the {download}`region and mouth assignments <roof_voids_v1.json.gz>`.

```{toctree}
:hidden:

fold_and_roof_protocol
roof_voids_protocol
```
