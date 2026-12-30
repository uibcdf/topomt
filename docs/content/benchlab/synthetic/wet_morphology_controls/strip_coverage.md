# Can one strip describe a whole groove?

Imagine measuring depth and width along the middle of a furrow.
How far can you carry that description towards its ends? Start with
the [three cuts](index.md#measure-local-depth-and-facing-walls)
and the [predictions recorded before measuring coverage](strip_coverage_protocol.md).

At 1.4 Å, extending the strip captures **98.4% of the available
volume** in each long cut. In one cut the walls are farther apart
than the depth, in the other they are closer together. Even the
compact well reaches **92.1%**. The well has interchangeable horizontal
axes. It offers no preferred direction along which to trace a groove.

```{figure} strip_coverage.png
:alt: Three openings at the same scale. Broad and narrow long cuts have nearly equal coverage. The compact opening has equal horizontal extents and gains the most coverage after extension.

The left column shows the opening accessible to the probe center.
The bars on the right measure volume. Dark teal marks a rectangle
at the opening and its clear prism below. Light teal adds free space
between the same end planes. Gold marks the two ends combined.
```

## What does each percentage measure?

The **span** includes all free space between the two end planes.
The **core** is the part we can certify as a continuous rectangular
prism from the roof down to the lower bound on depth. The difference
includes space between the rounded atomic surfaces. We have yet to
establish how much of that space has the same local shape as the strip.

The original strip lengths are 27.5 Å for the long cuts and 2.5 Å for the
well. Extend both ends until the distance to the end wall equals the
atomic radius plus the probe radius and a 0.001 Å margin. Each arrow
shows the change from the original to the extended strip on the
**same** opening and interior. All entries are percentages of the
full free opening area or the full volume available to the center.

| Cut | Probe (Å) | Opening in span | Opening in core | Volume in span | Volume in core |
| --- | ---: | ---: | ---: | ---: | ---: |
| Wide | 1.4 | 88.1 → 99.2 | 86.3 → 97.1 | 87.3 → 98.4 | 81.4 → 91.6 |
| Wide | 1.6 | 89.2 → 99.2 | 87.5 → 97.1 | 88.4 → 98.4 | 82.6 → 91.8 |
| Narrow | 1.4 | 88.0 → 99.2 | 84.4 → 95.0 | 87.2 → 98.4 | 78.0 → 87.8 |
| Narrow | 1.6 | 89.1 → 99.2 | 85.4 → 94.9 | 88.3 → 98.4 | 78.9 → 87.6 |
| Compact | 1.4 | 39.6 → 95.8 | 38.6 → 91.6 | 37.9 → 92.1 | 34.5 → 81.9 |
| Compact | 1.6 | 42.2 → 95.5 | 41.1 → 91.0 | 40.3 → 91.7 | 36.7 → 81.3 |

These are rounded midpoints of independent geometric bounds. Each
interval is at most 0.20 percentage points wide before rounding.
Equal displayed values can represent slightly different fractions.

Both radii preserve the local **groove candidate** in the wide cut
and **cleft candidate** in the narrow one. Each strip is longer than
the upper bound on transverse width, with depth and width in disjoint
ranges. In the compact well at 1.4 Å the extended length is 5.938 Å
and the width ranges from 5.938 to about 7.652 Å. Its local shape
remains **unresolved** under this test. All six cuts still have free
area and volume at both ends beyond the extended strip. Coverage alone
cannot decide which name best describes a whole topographic feature.
The [bent-trench comparison](../bent_trench_width/coverage.md)
adds two bands that overlap. It measures the common room and the
part of the pocket left outside both bands separately.

## What reaches Topography?

For every capture the strict DFND result contains one wet component
and one opening. The current catalogue registers `Pocket` (`POC-1`)
and `Mouth` (`MOU-1`) within that capture. The three local readings
above are observations in BenchLab. We keep the original feature
identities throughout the experiment.

Use `get_feature_opening_areas` and `get_feature_center_volume` for
the totals. Supply the two **original** end planes together to
`get_feature_joint_partition` with `include_volumes=True`. Blocking
the two internal passages separates a left end, a middle and a right
end. Each part still meets the same original opening. The planes
create no new exterior mouths.

| Cut | Probe (Å) | Opening (Å²) | Total (Å³) | Middle (Å³) | Each end (Å³) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Wide | 1.4 | 388.42 | 3794.99 | 3312.58 | 241.21 |
| Wide | 1.6 | 370.62 | 3538.45 | 3129.29 | 204.58 |
| Narrow | 1.4 | 193.43 | 1929.92 | 1683.42 | 123.25 |
| Narrow | 1.6 | 178.23 | 1740.55 | 1537.36 | 101.60 |
| Compact | 1.4 | 38.50 | 396.70 | 150.19 | 123.25 |
| Compact | 1.6 | 33.69 | 340.39 | 137.20 | 101.60 |

Each row recovers the total before rounding. The identical end volumes
in the narrow cut and the well have a geometric explanation. The
original planes lie 5 Å from the end walls in both designs. After
translation and reflection the atoms that can reach each end coincide.
The middle is what changes.

Python and Rust agree on the captured results, wet and dry graph
identities, ownership of the end positions, openings and measured
intervals. The public intervals overlap the independent bounds.
Only the lattice calculation below supplies the split of opening
area and the fractions for the extended spans.

## How can we check the geometry independently?

Measure coordinates in units of the 3.125 Å lattice pitch. The
floor is at $z=1$ and the roof at $z=5$. Write $E$ and $B$ for the
half-length and half-width between the wall planes. Their pairs
are $(6,3)$, $(6,2)$ and $(2,2)$ for the wide, narrow and compact
cuts. Write $w=E-|x|$, $t=B-|y|$, $u=z-1$ and let $\delta$ give
distance to the nearest integer. The expanded atomic radius $\rho$
in pitch units satisfies $17/16<\rho^2<5/4$ at both probes.

Outside the cut a lattice site lies within $\sqrt{3}/2$ of every
point inside the hull. Inside the cut the nearest site on each
complete sheet is obtained by rounding the two transverse coordinates.
The nearest squared distance is therefore

$$
\min\left\{
w^2+\delta(t)^2+\delta(u)^2,\quad
t^2+\delta(x)^2+\delta(u)^2,\quad
u^2+\delta(x)^2+\delta(t)^2
\right\}.
$$

**Connectivity.** Free points have $w,t,u>3/4$ because the two
rounding terms sum to at most $1/2$. Increase each distance below
$9/8$ at unit speed until it reaches $9/8$. For a moving distance
$d$, the term $d^2$ increases at a rate above $3/2$. Each moving
transverse term $(d-1)^2$ can decrease at a rate of at most $1/2$.
A sheet already at least $9/8$ away stays clear. This takes every
point to a connected inner box. The same motion works on the roof
and on each original plane where $w=1.6$. It preserves the side of
each plane in all three sectors. Each sector reaches the roof.

The independent finite validator checks the unsplit region and its
opening. Trim only the blocked layers within $3/4$ pitch of the five
sheets. Rounding the transverse indices now always selects sites
strictly inside the other walls. This leaves 183, 145 and 57 sites
respectively, with unchanged free space and no new free boundary.
In each case the validator assigns both end witnesses and their roof
projections to the region and opening matched to the public result.
The connectivity argument above also covers the three sectors.

**Area and volume.** At fixed $t,u$, consider the half-line $x\geq 0$.
The free intervals satisfy both inequalities below.

$$
\begin{aligned}
x &< E-\sqrt{\rho^2-\delta(t)^2-\delta(u)^2},\\
\delta(x)^2 &> \rho^2-\min\{t^2+\delta(u)^2,\ u^2+\delta(t)^2\}.
\end{aligned}
$$

The first bound stops the line at the end wall. The second removes
periodic gaps near the lattice sites. Bound the remaining length
over each transverse tile, clip to the chosen span and use reflection
in both horizontal axes. For area set $u=4$. The calculation uses
$2^{20}$ ticks per pitch, checked integer square roots with outward
bounds and 1024 or 2048 subdivisions per pitch. The points
$(\pm(E-1),1/2,4)$ and their vertical segments to the roof clear
every atom strictly, proving positive contributions beyond both ends.

## Reproduce the study

Run from the checkout with the development environment, a fresh
output directory `$out` and a release build of the strict clipping
extension at `$dfn_clip`. Each command reads the versioned inputs
and references directly from the checkout. The replay uses SciPy/Qhull,
one worker, shared faces, positive area for dry adjacency and a zero
size filter.

```bash
python -m devtools.benchlab.strip_coverage_reference "$out/strip_coverage_reference_v1.json.gz"
for case in wide narrow compact; do
    python -m devtools.benchlab.strip_coverage_replay "$out/strip_coverage_${case}_v1.json.gz" --case "$case" --rust-library "$dfn_clip"
    python -m devtools.benchlab.strip_coverage_topology "$out/strip_topology_${case}_v1.json.gz" --case "$case"
done
python -m devtools.benchlab.plot_strip_coverage "$out/strip_coverage.png"
```

Download the {download}`independent area and volume bounds <strip_coverage_reference_v1.json.gz>`.
Each DFND record binds its input geometry to the checked result.
The validator summaries retain the reduced model and certificate
digests and the region and opening assignments.

| Cut | Python and Rust | Finite validator |
| --- | --- | --- |
| Wide | {download}`DFND replay <strip_coverage_wide_v1.json.gz>` | {download}`Topology <strip_topology_wide_v1.json.gz>` |
| Narrow | {download}`DFND replay <strip_coverage_narrow_v1.json.gz>` | {download}`Topology <strip_topology_narrow_v1.json.gz>` |
| Compact | {download}`DFND replay <strip_coverage_compact_v1.json.gz>` | {download}`Topology <strip_topology_compact_v1.json.gz>` |

```{toctree}
:hidden:

strip_coverage_protocol
```
