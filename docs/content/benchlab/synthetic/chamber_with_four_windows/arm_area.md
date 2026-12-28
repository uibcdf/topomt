# Does the channel keep narrowing beyond this window?

Follow a probe from the core towards the bend in the
[arm with staggered walls](staggered_window.md). At 12.5 Å, the
probe center has just **0.47519 Å²** of free area in the section.
Look a fraction of an ångström farther along and the area grows.
Would you predict a wider passage at the next window?

In one arm you would be right. In the other, the next window is
almost five times tighter by area. The two arms differ only in the
radii of four atoms at 15 Å. We kept the probe radius at 0.9375 Å.

```{figure} arm_area.png
:alt: Both arms have a local minimum at 12.5 angstroms. At 15 angstroms one has about 0.10 and the other 1.81 square angstroms of free area.

Each point shows the area of the connected crossing containing the
axis. Dark circles are shared by both arms. The left panel magnifies
the central window. The right panel compares three successive windows
on a wider area scale. Only the measured stations are shown.
```

## Two distances answer different questions

Measure the free patch at three positions on a straight stretch,
$x-h$, $x$ and $x+h$. Take the change in area for each successive
pair in the direction of the bend. At $x = 12.5$ Å we obtain
the following changes in Å².

| Step $h$ (Å) | Arm | Change approaching $x$ | Change leaving $x$ | Reading |
| ---: | --- | ---: | ---: | --- |
| 0.15625 | Both | −0.01536 | +0.01536 | Local minimum |
| 0.31250 | Both | −0.06361 | +0.06361 | Local minimum |
| 2.50000 | Contracting | −1.33968 | −0.37525 | Successively smaller windows |
| 2.50000 | Reopening | −1.33968 | +1.33968 | Middle window is smallest |

The longer step compares 10, 12.5 and 15 Å. The areas start at
1.81488 Å² in both arms and end at **0.09994 Å²** or **1.81488 Å²**.
All three offsets of the [earlier search](staggered_window.md)
give the same distinction. A sequence of shrinking windows can
still have a wider stretch between them.

Carry the bounds through subtraction. For consecutive areas
$[a,b]$ and $[c,d]$ the change lies in $[c-b,d-a]$. A change
that includes zero leaves the comparison unresolved. Reversing
travel swaps the two changes and reverses their signs. Flipping
the plane normal at a fixed station leaves the area unchanged.

## Where should the chamber end?

In both arms, blocking the selected crossing at each of 16 positions
isolates the same outlet from the other three. We kept the three
other chamber cuts fixed and repeated the
[four alternative measurements](staggered_window.md#what-would-each-boundary-assign-to-the-chamber)
on the same Channel. Both short steps give the same descriptions.

| East cut (Å) | Local change towards the bend | Volume on the core side (Å³) |
| ---: | --- | ---: |
| 5.0000 | Minimum | 32.62512 |
| 12.1875 | Decreasing | 47.78691 |
| 12.5000 | Minimum | 47.94191 |
| 12.8125 | Increasing | 48.09691 |

**Two different cuts are local minima.** Even the three nearby
choices span 0.31000 Å³. Across all four, 32.62512 Å³ belongs to
the chamber in every alternative and 15.47178 Å³ depends on the
choice. Report the arm, direction and step with the area changes.
Keep the four extents available on the parent until there is
independent evidence for a particular boundary.

## Reading the area in Topography

Use the [physical section query](../../../user/reading_topography.md#does-a-physical-section-separate-the-passage)
with `include_portal_area=True`. Select the entry of `portals`
identified by `selected_portal` and read its `area_interval` when
`area_status` is `bounded`. The station selects one connected free
patch. Summing every patch on the plane could mix separate passages.
Check `remaining_components` to see which mouths still communicate.

## How the independent area was obtained

Expand the atomic spheres by the probe radius and intersect them
with a transverse plane. Use $H = 2.5$ Å as the unit of length.
In the square of side $H$ about the axis, the central patch is
bounded by disks centered at $(\pm1,0)$ and $(0,\pm1)$ in scaled
coordinates. Let $p$ and $q$ be the squared radii of those two
pairs after scaling.

At every station both lie strictly between $34/64$ and 1. The
origin is free. For $3/8 \leq m = \max(|y|,|z|) \leq 1/2$, the
squared distance to the nearest disk center is at most
$(1-m)^2 + m^2 \leq 34/64$. This closed band isolates the central
patch. The all-atom check excludes any other disk from the inner
square.

In the positive quadrant the exposed arcs meet at $(u,v)$, with
$u=1-\sqrt{p-v^2}$ and $v=1-\sqrt{q-u^2}$. Each right-hand side
maps $[0,3/8]$ into itself with slope at most $3/5$. The pair has
one intersection there. Each vertical free slice is a single
interval between the arcs or between the axis and an arc. It
narrows to zero at that intersection. Reflection across the axes
gives one connected patch. With $\delta=(q-p)/2$, set

$$
s=1-\sqrt{p+q-1-\delta^2},\qquad
u=(s+\delta)/2,\qquad v=(s-\delta)/2 .
$$

Integrating the two arcs and summing the four quadrants gives

$$
A=2H^2\left[s-p\arctan\frac{v}{1-u}
              -q\arctan\frac{u}{1-v}\right].
$$

We enclosed this expression by interval arithmetic and checked it
against an independent subdivision of the square. The DFND planar
integral used the full hull section. All 32 station intervals
overlapped their geometric references with widths below
$10^{-12}$ nm². Both normal directions and both strict backends
agreed on every station with the same SciPy/Qhull mesh per arm.
The wet and dry graphs and registered features stayed unchanged.

## Reproduce the comparison

Use fresh output paths and set `dfn_clip` to the compiled TopoMT
Rust clipping library. The readback checks the tracked reference
and the earlier Chamber records before interpreting the new areas.
The figure uses the tracked readback.

```sh
python -m devtools.benchlab.arm_area_reference reference.json.gz
python -m devtools.benchlab.arm_area_readback measured.json.gz --rust-library "$dfn_clip"
python -m devtools.benchlab.plot_arm_area comparison.png
python -m pytest --receptor=llm devtools/tests/test_arm_area_reference.py tests/test_arm_area_readback.py tests/test_feature_section_partition.py
```

[Predictions and acceptance criteria](arm_area_protocol.md) ·
{download}`All-atom reference <arm_area_reference_v1.json.gz>` ·
{download}`DFND areas, differences and Chamber volumes <arm_area_readback_v1.json.gz>`

```{toctree}
:hidden:

arm_area_protocol
```
