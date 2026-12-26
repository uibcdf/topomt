# Where can a probe leave a passage?

A probe in the middle of a narrow tube can reach the exterior. A probe in a
shallow groove can do the same. In the tube it has to travel to an end. In
the groove it can leave directly above the place where it sits. Can we recover
that distinction from the strict DFN, and does it help interpret a region
with dozens of openings?

## Fix the neighborhood before looking for an exit

Take three adjacent stretches of length 3 Å along the nominal axis, spanning
−4.5 to +4.5 Å. Place a probe at each midpoint and each end, giving seven
stations. A *local exit* must reach an actual opening of the atomic-center
convex hull while staying within the same stretch, allowing 1 Å beyond each
end. An internal cutting plane cannot supply an exit. The tube stations
follow a previously verified bent path. The groove stations have fixed
$y=0$, $z=5.5$ Å. Both lattices use $y=z=-2.75$ Å.

At each station, send twelve rays across the passage. Follow each ray for
up to 6 Å, recording the first contact with an expanded atom or a free
crossing of the hull. A ray can also reach the distance limit. The twelve
directions have unequal angular spacing, so their counts describe those
particular trials. A separate upward path can witness a local exit up to
12 Å away. Ruling out an exit requires evidence about the whole relevant
boundary, since a probe might follow a bent route.

## What the four geometries show

Each row summarizes 84 rays. The independent geometry and the strict DFN
agree on local escape at all seven stations of every profile.

| System | Probe (Å) | Hull openings in the component | Stations with a local exit | Atom first | Free hull first | 6 Å limit |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [Narrow tube](straight_tube_narrow_dense/index.md) | 1.2 | 2 | 0 / 7 | 84 | 0 | 0 |
| Narrow tube | 1.4 | 2 | 0 / 7 | 84 | 0 | 0 |
| [Surface groove](surface_groove/index.md) | 1.4 | 1 | 7 / 7 | 49 | 35 | 0 |
| Surface groove | 2.2 | 1 | 7 / 7 | 49 | 35 | 0 |
| [Regular lattice](pathological_perfect_cube/index.md) | 0.4 | 49 | 7 / 7 | 52 | 12 | 20 |
| [Displaced lattice](pathological_jittered_cube/index.md) | 0.4 | 49 | 7 / 7 | 50 | 8 | 26 |

```{figure} artifacts/local_exits_v1/wall_profiles.png
:alt: Direction-by-station grids. All tube rays hit atoms, the same five upward groove rays reach the hull at every station, and both lattices mix wall hits, hull exits and range limits.
:width: 88%

Each column follows one transverse plane. Each row follows one direction.
The distances in this figure refer to motion of the probe center.
```

**Tube.** At both radii the archived curved path reaches two distinct end
openings of one component. Every one of the 31 hull triangles projecting
into the padded central interval is covered by expanded atoms. The
certificate subdivides each triangle until all three corners of every
piece fit inside one ball. Convexity covers the entire piece. This rules
out escape anywhere through this part of the hull, including between stations.
Independently, neither end opening in the DFN has a carrier triangle in the
central interval. At 1.4 Å the transverse first contact is only
0.049–0.611 Å from the center across the sampled rays.

**Groove.** Five of the twelve rays leave through the same opening at each
station. The vertical route is 0.5 Å long. The independent result extends
continuously over $-8\le x\le8$ Å and $-2\le y\le2$ Å, from the received
middle atomic layer at approximately 3 Å to the top at approximately 6 Å.
For a center that fits anywhere in this prism, moving upwards only increases
its distance from atoms in or below the middle layer. The remaining atoms
are already laterally clear of the entire footprint at the largest probe.
Every fitting center there can therefore escape vertically at every radius
between the two received endpoint probes. A small box near $(1,0,3.5)$ Å
also proves that at least 0.001 Å³ becomes newly habitable and remains
able to escape as the probe shrinks. The proof covers this prism. The rest
of the groove has a [separate proof of escape in any available direction](blind_well_d6_r6/escape.md).

**Cubic lattices.** In both lattices the seven upward segments reach the
same opening within each structure. Their lengths range from 5.00 to
8.75 Å in the regular lattice and from 5.24 to 8.92 Å in the displaced
lattice. Some therefore extend beyond the wall survey. There is a measurable
geometric difference too. Within 6 Å the sampled rays reach five distinct
openings in the regular lattice and one in the displaced lattice. Across
the complete hull, all 49 openings in each structure match independent
witnesses, with a finite owner and source-atom patches.

The public result at 0.4 Å is one `Percolating` in the regular lattice and
one `Channel` with 49 `Mouth` children in the displaced lattice.
With either strict result, `topography.dfnd.dfn.region_graph['openings']`
gives each physical opening, its finite component and the IDs of its patches. The
seven positions provide evidence for locally exposed passage in both. They
leave open whether either component contains a laterally enclosed channel
elsewhere. [How the current catalog assigns a family](../../dfnd/classification.md)

The [paired lattice study](pathological_jittered_cube/lattice_exposure.md)
extends the seven stations to a continuous volume of directly exposed
positions and measures all 49 openings in each structure.

## Read straight exits from Topography

Use [the section exit query](../../user/reading_topography.md#can-the-probe-leave-sideways)
to read four straight directions at each prescribed section of the
registered feature. These rays stop at the actual hull instead of
the earlier 6 Å limit.

| Control | What the registered feature reports |
| --- | --- |
| Narrow tube at 1.4 Å | The two terminal openings communicate. All four directions are blocked at all seven stations. The continuous wall certificate above establishes the laterally enclosed band. |
| Groove at 1.4 Å | One upward exit at all seven stations through the same physical opening. The independent strip proves continuous escape between the stations. |
| Two partial lattices at 0.4 Å | At the entrance station with $y=-7.25$ Å, none of the four directions reaches the hull. Farther in, at $y=-5.75$ and $y=-5.4$ Å, two exits reach distinct patches of the same opening. |
| [Complete lattice](simple_cubic_lattice/index.md) at 0.625 Å | The ray through a hull edge is clear and reaches one opening. Its incident patches belong to both selected terminal sides, so its terminal role is ambiguous. |
| [Four-arm crossing](four_arm_crossing/index.md) | Along the west–east orientation the rays reach the north and south arms. Along the south–north orientation they reach east and west. |
| [Shifted aperture](chamber_with_laterally_offset_window/index.md) | Neither center section reaches the outer hull at the tested probe. The interior span beyond the shifted window still admits the independently checked two-segment path. |

{download}`Registered section exits <artifacts/local_exits_v1/public_section_exits_v1.json.gz>`
records the original graph and catalogue identities and all 108 sampled rays.
Both strict clipping backends give the same result.

## Allow a turn within the section

The [connected section query](../../user/reading_topography.md#can-the-probe-reach-an-opening-by-turning)
checks all paths that stay in a supplied plane or in the space between two
parallel caps. In the [four-arm crossing](four_arm_crossing/index.md), all
four rays fail in the plane at $x=0.32$ Å. The connected section reaches
both side arms. Move the section to $x=0.40$ Å and the station piece
loses both exits. Within a slab from 0.39 to 0.50 Å the station still
reaches both caps. Extending the slab back to 0.30 Å allows the probe
to step sideways and reach both side arms.

In the [complete lattice](simple_cubic_lattice/index.md), slabs of
half-width 1.5625 and 1.875 Å have four separate lanes. All four
reach both virtual caps and none reaches an original opening.
At half-width 2.1875 Å the lanes join and reach 16 original openings
on the side faces. The middle width preserves four lanes at exact
tangency. These are observations of the selected geometric windows
at a fixed probe size.

The tube's central section cannot reach the original hull. The groove's
central section can reach the same upper opening as its straight ray.
The earlier tube wall and groove strip results supply the independent
evidence over the full intervals.

{download}`Connected section and slab results <artifacts/local_exits_v1/connected_section_access_v1.json.gz>`
includes the physical opening witnesses, virtual cap contacts and
the independent slab partitions. Both strict backends reproduced it
byte for byte.

## Identify the wall and dry banks

Ask for [boundary areas of the chosen slab piece](../../user/reading_topography.md#what-forms-the-wall-of-a-passage-segment).
The curved wall is the expanded-atom surface facing the allowed probe
centers. A structural shore is a positive-area polygon shared by a dry
tetrahedron and a wet tetrahedron occupied by the selected piece.

| Slab at the tested probe | Original openings reached | Curved wall (Å²) | Wall atoms | Structural shores | Incident dry banks |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tube, central 3 Å | 0 | 6.10058 | 22 | 10 | 1 |
| Groove, central 3 Å | 1 | 33.04313 | 12 | 14 | 1 |
| Complete lattice, one lane at tangency | 0 | 24.54369 | 4 | 0 | 0 |
| Four-arm crossing, narrower slab | 0 | 1.55041 | 8 | 2 | 2 |
| Four-arm crossing, wider slab | 2 | 7.55551 | 14 | 16 | 3 |

The groove exposes more curved wall than the confined tube and still
reaches its upper opening. The lattice lane has an enclosing atomic wall
even though its wet tetrahedra have no incident dry bank. The crossing
reaches a further dry bank when the wider slab connects both side arms.

{download}`Slab wall and shore evidence <artifacts/local_exits_v1/slab_boundary_v1.json.gz>`
contains the area intervals by source atom, original bank IDs and the
clipped polygons with a free-center witness in each incident wet tetrahedron.

## Compare windows along one route

The [route query](../../user/reading_topography.md#compare-access-along-a-route)
checks every segment of a supplied polyline. Within each selected
interval, the probe can follow that clear segment to its midpoint. Every
position along the interval therefore has access to the same original
openings while it stays between the specified caps.

| Route at the tested probe | What the selected windows show |
| --- | --- |
| Narrow dense tube at 1.4 Å | The terminal windows reach different physical openings. Eight central oblique windows reach both caps with no access to the hull, within the independently covered band. |
| Surface groove at 1.4 Å | Three successive 3 Å windows reach the same upward opening. The measured central wall has 12 atoms and one incident dry bank. |
| Four-arm crossing | The wider 0.30–0.50 Å window reaches two side arms. The nested 0.39–0.50 Å window has no access to the hull. The wide and narrow walls have 14 and 8 atoms respectively. |
| Complete lattice at 1.875 Å | Two nested windows isolate the lane. The widest joins all four lanes and reaches 16 original openings. The full route has two distinct terminal openings. |

The lattice windows with no hull access cover 3.75 Å of the route after
merging their overlap. The wider window reaches the hull over its 4.375 Å
stretch, which includes all of that shorter stretch. Each observation
belongs to its window size.

{download}`Route access and wall profiles <artifacts/local_exits_v1/route_access_profile_v1.json.gz>`
contains the selected intervals, endpoint openings, exact length bounds
and wall areas. Both strict backends reproduced it byte for byte.

## How does the window size affect escape?

Center a window on a declared route station and try three widths. We
compare a fixed 3 Å window, one probe diameter and two probe diameters.
At the central station of the tube, all three windows are covered laterally.
In the groove and at the tested station in the crossing, the probe reaches
a side within all three. The complete lattice at 1.875 Å requires the
widest of the three to reach a side from the central station.

In the [rectangular lattice transfer](simple_cubic_lattice/index.md#does-the-window-scale-transfer-to-a-rectangular-lattice),
the 2.5 Å window confines the center while the same station reaches a
side within 3 Å. Each result describes the paths available within its
window. The larger window gives the probe room to travel along the lane
before turning to the side.

At the small probe in the complete lattice, both ends and lateral exits
use the same original opening. The study assigns roles by the physical
hull faces reached. On an edge shared by a terminal and a lateral face,
the witness is ambiguous. Within that same window, separate witnesses
reach the interior of each physical side. The virtual cutting caps are
reported separately.

{download}`Window scales and physical terminal roles <artifacts/local_exits_v1/route_window_policy_v1.json.gz>`
includes the original hull witnesses, requested and effective windows,
terminal facets and independent paths or coverage bounds.

## Where along a route is there a side exit?

Move a window one probe diameter wide along a checked route. For each
stretch, use a smaller slab common to every window position. A side exit
within that slab is reachable from everywhere on the stretch. A larger
slab contains every window over the stretch. If that whole slab has no
side exit, all those window positions are laterally confined. We keep the
remaining stretches unresolved after two rounds of subdivision.

| Route | Length (Å) | Laterally confined (Å) | Lateral escape (Å) | Unresolved (Å) |
| --- | ---: | ---: | ---: | ---: |
| Narrow dense tube | 20.49 | 20.49 | 0 | 0 |
| Surface groove transect | 9 | 0 | 9 | 0 |
| Four-arm crossing, west to east | 15 | 12.19 | 2.34 | 0.47 |
| Cubic lattice at 0.625 Å | 10 | 0 | 10 | 0 |
| Cubic lattice at 1.875 Å | 10 | 0 | 8.33 | 1.67 |
| Rectangular lattice at 1.25 Å | 12.5 | 0 | 11.25 | 1.25 |

The tube can reach its physical ends while remaining laterally confined
throughout the route. In the crossing, the central 2.34 Å with lateral
access lies between two confined stretches, with 0.23 Å unresolved at
each transition. In the rectangular lattice, the independently known
confined band at the center is about 0.077 Å wide. It lies within the
unresolved range of the chosen refinement. The center of the 1.875 Å
cubic lattice is a tangent case with no finite confined span at that
location.

{download}`Route-wide confinement and lateral escape profiles <artifacts/local_exits_v1/route_window_coverage_v1.json.gz>`
includes exact length bounds, checked windows, their original hull
witnesses, and the start and end of each interval along the route.
The [paired-lattice transfer](pathological_jittered_cube/lattice_exposure.md#follow-the-same-route-across-both-lattices)
checks the original regular and displaced cases at 0.4 Å.

## What can the probe body reach from a window?

The window restricts the probe center. The sphere can still reach a
shore or extend into a dry tetrahedron beyond a cutting plane. We checked
this separately in the confined middle of the tube and in a window of
the crossing with two side exits.

| Measurement | Tube | Crossing |
| --- | ---: | ---: |
| Atoms supporting the wet piece | 8 | 19 |
| Atoms the probe can touch | 22 | 14 |
| Structural shores reached | 8 of 10 | 16 of 16 |
| Other shores reached | 7 | 4 |
| Dry tetrahedra with certified positive body reach | 13 | 13 |

In the tube, the probe can touch 14 atoms outside the tetrahedra that
support the piece. In the crossing, five supporting atoms contribute no
verified contact. We also found dry placements as far as 1.121 Å beyond
a cutting plane in the tube and 0.750 Å in the crossing. The counts and
distances refer to each selected window and probe. The dry witnesses
certify positive partial volume in the indicated cells.

{download}`Probe-body placements and atom contacts <artifacts/local_exits_v1/slab_probe_body_v1.json.gz>`
contains the exact center, shore and dry-cell witnesses, per-cell volume
certificates and atomic contact constructions.

## How much dry volume can the probe sweep?

For the two selected windows, keep the center in the same connected
piece and measure the space covered by the probe in **all** original
dry tetrahedra. The calculation counts overlapping placements once.

| Measurement | Confined tube | Exposed crossing |
| --- | ---: | ---: |
| Dry volume swept (Å³) | 6.6278–7.3507 | 0.06625–0.12115 |
| Dry cells reached | 14 of 402 | 15 of 184 |
| Reached cells without a shore on the selected component | 1 | 2 |

The three cells without a shore have explicit placements with the center
inside the selected window. Every examined dry cell has a reached or
excluded decision. The reported intervals preserve the uncertainty of
the total volume at the chosen refinement budget.

{download}`Complete dry-sweep intervals and witnesses <artifacts/local_exits_v1/slab_past_beach_v1.json.gz>`
contains the bounds for every original dry cell and the support identities.

## Register a local wet-wall contact

These controls start with two tetrahedra that share a triangle in the
$z=0$ plane. Its vertices are $(3,4,0)/16$, $(3,-4,0)/16$ and
$(-5,0,0)/16$ nm. The wet and dry tips are $(0,0,12)/16$ and
$(0,0,-3)/16$ nm. The common triangle has area $1/8$ nm².
In the fourth control, a second wet tetrahedron connects to the first
and can reach a different shore from farther away.

| Control | Probe radius (nm) | Incident region | Saved contact |
| --- | ---: | --- | --- |
| Five sites, atom radii $1/8$ nm | $5/16$ | Reached | `VOI-1` reaches piece `0` from region `0`, with dry carrier `1`. The certified disk has area about $7.14\times10^{-11}$ nm². |
| Five sites, atom radii $5/32$ nm | $15/64$ | Threshold | None. The limiting placement gives no strict local disk. |
| Five sites, atom radii $5/32$ nm | $31/128$ | Gap | None. The independent bound exceeds the probe radius. |
| Six sites, asymmetric pair | $1/2$ | Gap | None. An explicit free path reaches a placement in the other wet tetrahedron, and whole-feature reach is positive. |

The disk certifies positive reach for one placement. Its size is governed by
the clearance of the selected witness and provides a lower bound on local
coverage. The independent check uses the triangle's three support lines and
tests containment in the ball with rational arithmetic. The dry bank records
structural incidence. Its carrier vertices alone assign no contact to an atom.

{download}`Exact input and registration records <artifacts/local_exits_v1/wet_wall_contacts_v1.json.gz>`
include the centers, radii, probe, source keys and rational placement. To replay
the four checks, run `python -m devtools.benchlab.local_wet_wall_contact observations.json.gz`
from a source checkout, using a disposable output location.

## Inspect or reproduce a measurement

The [dry components and escape study](surface_groove/passage_banks.md)
revisits the seven tube and groove stations. It separates a detour
along the route from a way out through the side and checks which dry
components share a surface.

For a complementary [whole-component survey](surface_groove/opening_shape.md),
compare the free hull area by strip, volume-weighted shape and the curved
wall facing the probe in the tube, groove and shallow well.

Open the [measurement notebook](local_exit_measurements.ipynb) to choose a
case, probe, station and direction. It shows the atom IDs at first contact
(including ties), the outward distance bounds in nm, and the native patches
of an opening. The bounds have width at most $2^{-64}$ nm on the exact
received numerical model. Contact excludes the probe. Each free segment
and first-wall bound is checked against all atoms.

The tube's molecular reader assigns argon a radius one binary64 step
larger than the stored validator model. The directional survey uses the
stored radii exactly. We also checked the two-ended path and the public
`Channel` on the molecular reader's own model. The downloads identify
both models. The other three geometries use identical model hashes in the
survey and the public query.

Download the {download}`notebook <local_exit_measurements.ipynb>` and its
{download}`protocol <artifacts/local_exits_v1/protocol.json>`,
{download}`independent certificates <artifacts/local_exits_v1/reference.json>`
and {download}`DFND observations <artifacts/local_exits_v1/observations.json>`.
Keep the four files together to run the notebook outside the checkout.

From the repository, `python -m pytest tests/test_local_exit_study.py`
rebuilds the independent controls and replays these comparisons on every
available strict backend.

```{toctree}
:hidden:

local_exit_measurements
```
