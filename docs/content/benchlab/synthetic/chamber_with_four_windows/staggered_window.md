# Where is the tightest part of a window?

A probe enters a window between two pairs of atoms. The first pair
limits motion from side to side. A little farther along, the second
pair limits motion up and down. Where does the probe have the least
room?

**It depends on what we measure.** A sphere whose center follows
the axis fits most tightly at either pair. A probe of fixed radius
has the smallest area available for its center halfway between them.
At that position the axial fit is actually the most generous within
this short stretch.

| Position from the core | Limiting sphere radius on the axis (Å) | Free area for a 0.9375 Å probe |
| ---: | ---: | --- |
| 12.1875 Å | 1.25000 | Larger than the minimum |
| **12.5000 Å** | **1.26946** | **Minimum of 0.47519 Å²** |
| 12.8125 Å | 1.25000 | Larger than the minimum |

The limiting radius measures the distance from the axis point to
the nearest atomic surface. The area counts all allowed positions of
the probe center in a transverse square of side 2.5 Å. Both measurements
refer to the supplied straight leg of the east arm. Finding the widest
route through the whole Channel would be a different problem.

## Does the arm keep narrowing?

We moved the four wall atoms at 12.5 Å in each of the
[two earlier geometries](window_transition.md). The first pair moved
0.3125 Å toward the core and the second pair moved the same distance
away. The geometries still differ only in the radii of four more atoms
at 15 Å. Their expanded spheres stay outside the construction box.

We ran the [interval search](window_localization.md) from the core
toward the bend. Each run found eight search intervals. The one
around the moved atoms retained a range of possible positions for
its area minimum. **All six ranges contain the midpoint and exclude
both planes of atom centers.** The exact location in the first table
comes from the independent geometry below.

| Sampling offset in steps of 0.625 Å | Contracting arm (Å) | Reopening arm (Å) |
| ---: | ---: | ---: |
| 0 | 12.2558–12.7393 | 12.3046–12.6954 |
| 1/2 | 12.2656–12.7344 | 12.3046–12.6954 |
| 1/3 | 12.2786–12.7084 | 12.2493–12.7377 |

To see which way the passage changes, read three consecutive
minimum areas in the direction of travel. The bounds in both tables
of intervals are rounded outward. Each area range covers all three
sampling offsets.

| Minimum along the arm | Contracting arm (Å²) | Reopening arm (Å²) |
| --- | ---: | ---: |
| Previous window at 10 Å | 1.7969–1.8356 | 1.7969–1.8356 |
| Staggered window | 0.4577–0.4930 | 0.4577–0.4930 |
| Next window at 15 Å | 0.0979–0.1046 | 1.7969–1.8356 |

Even the largest possible area at the middle window is smaller than
the smallest at the previous window. In one arm this decrease continues.
In the other arm the passage widens again. We can distinguish the two
trends **without choosing a point inside the interval**. This comparison
uses areas alone. It requires three consecutive interior minima and
keeps uncertain comparisons unresolved.

Do these arms already look different just past the central window?
The [two-scale comparison](arm_area.md) measures the connected
crossing at each station and keeps all four possible chamber cuts.

## What would each boundary assign to the chamber?

We kept the west, north and south cuts fixed. For the east cut we
tested the earlier interior alternative, each plane of atom centers
and the midpoint specified by the construction. Each row gives the
connected space available to probe centers on the core side of the
four cuts. Both geometries gave the same values to the precision shown.

| East cut | Central volume (Å³) | Change from the construction (Å³) |
| ---: | ---: | ---: |
| 5.0000 Å | 32.62512 | −15.31679 |
| 12.1875 Å | 47.78691 | −0.15500 |
| **12.5000 Å** | **47.94191** | **0** |
| 12.8125 Å | 48.09691 | +0.15500 |

The three nearby choices span just **0.31000 Å³**. Including the
earlier section increases the disputed volume to **15.47178 Å³**.
Every choice separates the center from four arms, each with its
original outlet. All four paths remain open and the direct chord
to the turned outlet remains blocked.

On the same SciPy/Qhull triangulation, both strict DFND backends
and the public `Topography.evaluate_feature_chamber` query agree
with the independent all-atom check. For every cut the volume
intervals overlap and each is at most 0.000001 Å³ wide. The query
on `CHA-1` returns `multiple_extents` and preserves the captured
Channel. Both backends also recover the reference volumes common
to all four alternatives, possible in at least one, and disputed
between them.

The trend describes a particular arm, probe and direction of travel.
Both geometries admit the same four cuts even though only one passage
keeps narrowing. The trend alone cannot tell us which boundary to use
for a separately registered chamber.

## Why the two minima differ

Let {math}`H=2.5` Å, {math}`c=12.5` Å, {math}`t=(x-c)/H` and
{math}`d=1/8`. Consider only the interval {math}`|t|\le d` between
the two pairs. Divide the transverse coordinates by {math}`H`.
Each atom has radius {math}`H/2`. The distance from an axis point
to the nearer pair of centers gives the limiting radius

```{math}
\rho(t)=H\left(\sqrt{1+(d-|t|)^2}-\tfrac12\right).
```

This radius is smallest at either end. For the fixed probe, each
expanded atom instead cuts a disk from the square. The squared
disk radii for the pairs on the two transverse axes are

```{math}
r_y^2=(7/8)^2-(t+d)^2,\qquad
r_z^2=(7/8)^2-(t-d)^2.
```

Only these disks can bound the free patch. For
{math}`m=\max(|y|,|z|)` between {math}`1/4` and {math}`1/2`, the
squared distance to a disk center is at most
{math}`(1-m)^2+m^2\le 5/8`. Even the smallest disk has squared
radius {math}`45/64`. The [independent checks](https://git.uibcdf.org/MolI/topomt/src/branch/main/tests/test_staggered_window.py)
verify that every other expanded atom clears the inner prism and
that no other atom limits the axial radius.

In the positive quadrant the exposed arcs meet at {math}`(u,v)`,
where {math}`(1-u)^2+v^2=r_y^2` and {math}`u^2+(1-v)^2=r_z^2`.
The intersection is unique in the inner square. Solving the first
equation for {math}`u` gives {math}`1-\sqrt{r_y^2-v^2}`, and the
second gives the analogous expression for {math}`v`. Both maps
take {math}`[0,1/4]` into itself with slope at most
{math}`2/\sqrt{41}<1`. Subtraction gives {math}`u-v=2td`.

Let {math}`\alpha=\arctan(v/(1-u))` and
{math}`\beta=\arctan(u/(1-v))` be the exposed arc angles.
As a disk expands, the quadrant loses area at a rate equal to its
exposed arc length per unit increase in radius. For total free area
{math}`A`, the normalized quadrant area {math}`G=A/(4H^2)` therefore
satisfies

```{math}
G'(t)=(t+d)\alpha+(t-d)\beta=t(\alpha+\beta)-d(\beta-\alpha).
```

For {math}`t>0`,

```{math}
0\le\beta-\alpha\le\tan\beta-\tan\alpha
=\frac{(u-v)(1-u-v)}{(1-u)(1-v)}\le 2td.
```

Since {math}`u,v\ge1/8`, we have
{math}`\alpha+\beta\ge2\arctan(1/8)>2d^2`. Thus {math}`G'(t)>0`
to the right of the midpoint. Reflection exchanges the two pairs.
The minimum is unique between the planes. At the midpoint both arcs
end at {math}`u=v=s=(1-\sqrt{1/2})/2`. Integrating the two arcs gives

```{math}
A_{\min}=4H^2\left[s-\tfrac34\arctan\left(\frac{s}{1-s}\right)\right]
\simeq 0.47519421\ \text{Å}^2.
```

## Reproduce the experiment

The [protocol](staggered_window_protocol.md) fixes the geometry,
area comparison and four cuts. Use fresh output paths and set
`dfn_clip` to the compiled TopoMT Rust clipping library. Each
`--verify` command checks the digest of the frozen predictions
before evaluating its geometry.

```sh
python -m devtools.benchlab.staggered_window predictions.json.gz
python -m devtools.benchlab.staggered_window contracting.json.gz --verify predictions.json.gz --case contracting --rust-library "$dfn_clip"
python -m devtools.benchlab.staggered_window reopening.json.gz --verify predictions.json.gz --case reopening --rust-library "$dfn_clip"
python -m pytest --receptor=llm tests/test_staggered_window.py
```

{download}`Frozen area profiles <staggered_window_predictions_v1.json.gz>` ·
{download}`Checked contraction <staggered_window_contracting_v1.json.gz>` ·
{download}`Checked reopening <staggered_window_reopening_v1.json.gz>`

[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[Chamber registration in TopoMT #38](https://git.uibcdf.org/MolI/topomt/issues/38)

```{toctree}
:hidden:

staggered_window_protocol
arm_area
```
