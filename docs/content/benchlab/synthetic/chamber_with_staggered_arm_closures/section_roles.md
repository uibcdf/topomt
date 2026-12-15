# A window, a throat and a mouth on one arm

Imagine a probe moving from a chamber to the exterior. It passes
through the chamber window at **5 Å**, squeezes through a throat at
**7.5 Å** and reaches the mouth at **10 Å**. All three places belong
to the same passage. Which of them can we locate by measuring the
area of a cross section?

[Inspect the four profiles in Jupyter](inspect_section_roles.ipynb).
The positions come from the construction. We ask how well the
minima recover them, keeping the axis fixed.

## Move four walls closer

Start with the [extended chamber](window_shape.md). At 5, 7.5 and
10 Å, the probe center has the same space to move sideways.
Enlarge four wall atoms at 7.5 Å by 0.15625 Å in radius. Their
neighbors and the window remain in place. The opening at 7.5 Å
loses about three quarters of its area.

The table shows **connected area in Å²** at four atomic layers,
for a probe of radius 0.9375 Å. Each cut includes the whole hull.
Measure the free patch containing the axis, as in the
[120° bend](../two_chamber_tube/apertures.md).

| Passage | 2.5 Å | 5 Å | 7.5 Å | 10 Å |
| --- | ---: | ---: | ---: | ---: |
| Uniform tube | 0.41165 | 0.41165 | 0.41165 | 0.41165 |
| [Tapered arm](../chamber_with_tapered_arm/index.md) | 0.41165 | 0.22798 | 0.09994 | 0.02468 |
| Extended chamber | 1.50268 | 0.41165 | 0.41165 | 0.41165 |
| Same chamber with a tighter throat | 1.50268 | 0.41165 | 0.09994 | 0.41165 |

The smallest layer in the taper is the **mouth**. Its window is
at 2.5 Å. In the edited chamber the smallest layer is the **throat**.
The unedited chamber gives a three-way tie. The uniform tube has
no chamber at all. Area alone cannot identify a window.

## Shift the stations

Measure every 1.25 Å, then every 0.625 Å. Repeat each scan with its
interior stations shifted by half a step. Keep both endpoints. The
following positions in Å include every tied minimum of connected area.

| Passage | Both aligned grids | Shift by 0.625 Å | Shift by 0.3125 Å |
| --- | --- | --- | --- |
| Uniform | 0, 2.5, 5, 7.5, 10 | 0, 10 | 0, 10 |
| Taper | 10 | 10 | 10 |
| Extended | 5, 7.5, 10 | 10 | 10 |
| With tighter throat | 7.5 | 6.875, 8.125 | 7.1875, 7.8125 |

The uniform tube repeats a ring of atoms. Moving off a ring leaves
more room. The shifted scans miss every interior ring while still
hitting both ends. The apparent preference for the ends comes from
the sampling. In the last row the two minima bracket the known
throat. Selecting just the first would introduce a directional bias.

The centered disk tells part of the story. In the extended chamber
its radius is 0.3125 Å at all four layers. At 2.5 Å an opening can
widen in one direction while remaining just as tight in another.
Measuring the area reveals that widening.

## Follow the exit into Topography

The uniform control gives one `Channel` with two `Mouth` children.
Each chamber model gives one `Channel` with four. In both extended
models the east endpoint belongs to the same kind of feature, a
mouth supported by two hull patches. The maximum nearest-opening
depth remains seven interior crossings. The area change at the
throat is visible even when these counts stay fixed.

The coordinates and probe are supplied. DFND checks connectivity
and assigns exterior openings to the registered parent. The chamber
window and the throat are study landmarks. They have no additional
feature IDs. The [public depth query](../../../user/reading_topography.md#how-deep-is-a-pocket-and-what-if-there-is-no-exit)
also works when a map includes a pocket and enclosed voids.

## Repeat the checks

Place the {download}`notebook <inspect_section_roles.ipynb>` and
{download}`four models and 132 sections <section_roles_v1.json.gz>`
together. The [protocol](section_roles_protocol.md) specifies the
grids and the independent controls. The reader checks the original
models, disk radii and sampled minima. The total area bounds from
independent subdivision cover all pieces together. Selecting the
connected piece uses DFND's planar partition.

```{toctree}
:hidden:

section_roles_protocol
inspect_section_roles
```
