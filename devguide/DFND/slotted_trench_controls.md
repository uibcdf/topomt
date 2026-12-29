# A trench with a slot above it

Reserved on 29 December 2026 under [#178](https://git.uibcdf.org/MolI/topomt/issues/178)
and [#179](https://git.uibcdf.org/MolI/topomt/issues/179) before any
solver runs on these inputs. Apply the [four-control review](wet_morphology_hierarchy.md#decision-after-the-four-trench-controls).
Hold the existing local shape comparison and course selector fixed.
This panel tests new geometry in a familiar class of planar cuts.
It cannot qualify an arbitrary curved opening.

## Construction

Use units of $h=0.25$ nm and atom radius $h/2$. Site abscissas are
$3i/4$ for $i=-4,\ldots,4$. Ordinates are integers from −2 to 2.
Keep the complete floor at zero and the four vertical walls at
$x=\pm 3$ and $y=\pm 2$ at every listed level. Keep the corner
sites once and assign indices in lexicographic coordinate order.
The atom center hull is the box with height $H$.

| Input | Levels above zero | Additional sites | Prediction |
| --- | --- | --- | --- |
| shallow | 1, 2 | none | an elongated exposed course wider than deep |
| deep | 1, 2, 3, 4, 5 | none | an elongated exposed slit deeper than wide |
| boundary | 1, 2, 25/8 | none | a tie at the center for the smallest probe |
| slot | 1, 2, 3, 4, 5 | both rows $y=\pm1$ on top | a deep interior with a restricted entrance |

Use probes $r/h=3/8,1/2,5/8$. In lattice units the excluded radius
$R=1/2+r/h$ is 7/8, 1 or 9/8. Tangent centers are excluded.

## Predictions from the geometry

The floor and side walls have covering radii below 7/8, even with
the 9/8 step in the boundary model. Only the top can open.
All four models have a clear station $(0,0,H-3/4)$. Expect one
connected region at each radius. Check the entire inventory with
the independent power-cell validator, including any unexpected
components. Bound each volume to absolute width $10^{-9}$ nm³.

On the three plain models the central vertical route reaches the
top at all three probes. Expect a single opening. Along
$|x|\le 7/4,y=0$, the depth to the floor lies between
$H-R$ and $H-\sqrt{R^2-(3/8)^2}$. At half depth, a complete
bank on each side places the width between $4-2R$ and
$4-2\sqrt{R^2-(3/8)^2-(s/2)^2}$ where $s$ is the largest vertical
step. For the shallow and deep models these intervals are disjoint
and the strip is longer than the upper width. In the boundary
model at $R=7/8$, depth at $x=0$ is $9/4$ and the half-depth
station is at $z=2$. Width there is exactly $9/4$. A strict
ordering cannot hold along the entire strip. Keep competing
or unresolved observations, including changes with probe radius.

The input-only segment check exposed an additional negative control
before the first topology or native run. At the largest probe the
two outer routes at $x=\pm 15/8$ end exactly $9/8$ from the end
walls. Both touch even on the three plain models. Expect the five
other supplied routes to stay open on each plain model.

Adding the slot preserves the half-depth banks of the deep case.
The full interior box $[-3/2,3/2]\times[-1/2,1/2]\times[3/2,7/2]$
clears all sites on both deep models throughout the probe interval.
It holds 93.75 Å³ of possible centers. Access can change while
this support remains.

* At $R=7/8$ expect one connected slot, with a free vertical route
  above the station.
* At $R=1$ the lip rows meet on the centerline at every lattice
  abscissa. At these abscissas the entire transverse section of
  the top is blocked. The end walls exclude the two outermost
  intervals. Expect six separate openings. Test an interior segment
  from the station parallel to $x$ followed by a vertical segment at
  each of $x=\pm3/8,\pm9/8,\pm15/8$ with $y=0$. The direct path
  from the original station ends at contact.
* The furthest a top point can be from its nearest lip or side
  site is $\sqrt{1+(3/8)^2}=\sqrt{73}/8$. The route at $x=3/8$
  reaches this limit from below. Thus the last escape closes at
  $r=h(\sqrt{73}/8-1/2)$, before the largest probe. Expect a
  single enclosed volume then. A failed straight path at the
  intermediate probe cannot justify enclosure.

## Tests to run without tuning

1. Freeze the input and independent references before the native
   replays. Check strict Python and Rust on SciPy/Qhull with shared
   faces, positive-area dry adjacency, one worker and no size filter.
   Compare wet and dry graphs, individual witnesses, actual aperture
   ownership, volumes, paths and public records. Track the fixed
   station and the six paths independently of feature IDs.
2. For a single planar top opening use the existing
   [section selector](../../devtools/benchlab/shallow_section_routes.py)
   at half a probe below the opening. Measure its route with
   [the existing wall bounds](../../devtools/benchlab/local_wet_shape.py)
   in spans of at most one probe radius. Retain every unresolved
   interval. Report the supported runs and their extent. A missing
   route, multiple openings or an unqualified run gives no whole
   shape. Do not pick one of the six openings to force a reading.
3. Score the supplied central strip separately from automatic recovery.
   At the tie require abstention on a uniform strict order. Compare
   the deep and slotted cases for a local shape that coexists with a
   later loss of every exit. Record evidence for a pocket-like interior
   only with persistence and independent closure. Report fixed-probe
   families separately. Do not change a family, assign a second ID,
   or extrapolate a supplied support to a whole feature in this test.
