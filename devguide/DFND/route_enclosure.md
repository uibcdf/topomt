# Where can the probe leave a passage sideways?

**16 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180) ·
[pre-run protocol](route_enclosure_protocol.md) ·
[saved observations](../evidence/dfnd_route_enclosure_v1.json.gz)**

A 0.4 Å probe can traverse the entire 15 Å axis of each prism. At
which positions can its center reach the lateral hull while staying in
the same cross-section? This question distinguishes two routes with
equal total enclosure and opposite midpoint access. It also reveals an
interior stretch of confinement between two separate openings.

The [developer estimator](../../devtools/benchlab/route_enclosure.py)
receives the steric model and strict DFN. It recovered the axis and
the reference length intervals on the [nine original variants](square_window_passage.md)
and two additional controls. The independent comparison supplies the
reference endpoints, layer positions and expected profiles only after
measurement. The public family plays no part in finding the route.

## What was measured

Lengths in Å are rounded to three decimals. Each end length runs from
that end to the first lateral escape. The total counts the union of the
enclosed intervals once. With a continuous wall, both end lengths span
the entire passage. Side exits count physical openings, excluding the
two ends. The last column records the public family of the whole region.

| Control | Entry | Exit | Total | Midpoint | Side exits | Family |
| --- | ---: | ---: | ---: | --- | ---: | --- |
| No added layer | 1.461 | 1.461 | 2.923 | Escape | 1 | Percolating |
| One | 3.336 | 1.461 | 4.798 | Escape | 1 | Channel |
| Two | 5.211 | 1.461 | 6.673 | Escape | 1 | Channel |
| Three | 7.086 | 1.461 | 8.548 | Escape | 1 | Channel |
| Four | 8.961 | 1.461 | 10.423 | Enclosed | 1 | Channel |
| Four around a central gap | 5.211 | 5.211 | 10.423 | Escape | 1 | Channel |
| Five | 10.836 | 1.461 | 12.298 | Enclosed | 1 | Channel |
| Six | 12.711 | 1.461 | 14.173 | Enclosed | 4 | Channel |
| Seven | 15.000 | 15.000 | 15.000 | Enclosed | 0 | Channel |
| Two gaps | 1.461 | 1.461 | 7.721 | Enclosed | 2 | Channel |
| Four small obstacles | 1.461 | 1.461 | 2.923 | Escape | 1 | Percolating |

**Two gaps.** From the chosen entry, lateral escape occurs from
1.461 to 4.164 Å and from 8.961 to 13.539 Å. The central bridge of
4.798 Å agrees with the independent prediction $b+2h$ in the protocol.
Taking the extreme positions of *all* lateral openings together would
erase it. The two end lengths alone would also miss it.

**Four small obstacles.** Each normal hits an obstacle over the middle
1 Å. The resulting total enclosure bounds are 2.923 to 3.923 Å.
The diagonals demonstrate escape throughout that gap and reduce the
upper bound to 2.923 Å at the stated display precision. A finite set
of blocked directions can leave a section unresolved. Counting those
failures as evidence of a wall would overestimate confinement.

**Four windows.** At six added layers the four lateral openings
project onto the same interval. A length sum would count the same
stretch four times. Keep each destination and measure the union.
[Negative tests](../../tests/test_route_enclosure.py) exchange the
two separated openings, then exchange two coincident projections.
Only checking the spatial destinations distinguishes the second pair.

## Two bounds on the same route

1. **Choose a chord.** Find planar openings with a unique attained
   clearance maximum in the interior of their supporting plane face.
   Use the [opening calculation](../../devtools/benchlab/opening_points.py)
   with equal-radius carrier triangles and an all-atom check. Require
   an opposing parallel pair, a common normal, perpendicular sides,
   one opening per end and a strictly free segment. Select the unique
   longest eligible chord. Reject a tie, as on the symmetric cube.
   This selects a route for these prisms. It gives no global path
   optimum.
2. **Bound possible escape.** Keep the DFN patch partition for each
   lateral opening. In a clipped triangle the nearest expanded sphere
   determines exclusion. A fixed axial plane cuts the triangle in a
   segment or a limiting point. Squared distance to that sphere is
   convex along the segment, so a free point implies a free endpoint.
   The free edge intervals suffice to bound the projection. Round the
   extreme positions outward per opening. Outside the resulting union
   a lateral exit in that section is impossible even along a curved
   path. Inside the union, obstacles may still prevent the center on
   the route from reaching the opening.
3. **Witness escape.** Let $a$ be the start, $v$ the end minus the
   start, and $w$ a transverse displacement to a side or corner.
   Sweep the segment $a+tv+uw$ with $0<u<1$ and check both endpoints
   as well. Since $v$ and $w$ are orthogonal, the nearest $u$ for an
   atom at $c$ is the dot product of $c-a$ and $w$ divided by the squared
   norm of $w$ and clipped to $[0,1]$, independent of $t$. The squared
   distance then has the form $d^2+|v|^2(t-t_c)^2$, with $t_c$ the
   axial projection parameter of the atom. Remove the entire closed
   interval where this distance is at most the squared expanded radius.
   Round each removal outward. The surviving open intervals witness
   escape continuously. The lateral endpoint moves continuously within
   one opening on each interval. Identify it at the midpoint and save
   the displacement, interval and destination.
4. **Combine the results.** For each opening keep its projected extent
   and the union of witnessed escape intervals. With $P$ the union of
   all projections, $W$ the union of all witnessed intervals and $L$
   the chord length, total enclosed length lies between
   $L(1-|P|)$ and $L(1-|W|)$ in normalized axial coordinates.
   The record stores positive-length enclosed, escape and unresolved
   intervals separately. Positions at the bounds require a point
   check. A single tangency interrupts an otherwise clear sweep even
   when it has zero length. Neither terminal plane counts as a side exit.

## Independent checks and replay

The [replay](../../devtools/benchlab/route_enclosure_study.py) compares
entry, exit, total and each lateral onset and end with the geometric
predictions. All length intervals overlap the reference and meet the
$10^{-10}$ Å width budget after adding corner directions. The midpoint
is checked separately. Rational arithmetic and outward square-root
bounds refer to the supplied binary64 values. The tolerance describes
numerical enclosure for those inputs. It says nothing about uncertainty
in atom radii or coordinates.

For each backend, checked power cells recover one region per query and
match all 294 DFN node witnesses and 132 hull patch witnesses. The
validator independently locates the destinations of all 88 swept
segments at their interval midpoints. The algebra above supplies
continuity between the limits. All 36 physical openings are available
on the parent through `get_feature_depth_profile`. Thirty have a
registered mouth. The six openings of the two percolating parents
remain accessible through the parent without a child. The opening IDs,
patches, parent links and route observations agree between the Python
and Rust strict clipping runs on the same SciPy mesh.

The protocol and controls were committed at `bb0af1a`, the estimator,
replay and evidence at `d4b897d`. The attribution in the file preserves
the editable installation's version string. Use the commits for source
identity. The archived SHA-256 is
`25c6d3981ba80b19feb73c69a0b3e3884340e394c075fe8e9b5a39bb13602aac`.

Use the [square-window environment](square_window_passage.md#evidence-and-reproducibility)
and a fresh scratch directory `T`. The strict query uses shared faces,
face-based dry grouping, no size filter and one worker. Both runs use
the same Python profile calculation. Compare profiles separately from
the software attribution and recheck local IDs if the mesh changes.

```bash
python -m devtools.benchlab.route_enclosure_study "$T/route_enclosure.json.gz"
python -m pytest --receptor=llm tests/test_route_enclosure.py
```

The complete replay on Ixtlilton used Python 3.14.10, SciPy 1.18.1
and one CPU. It took 42.80 s and peaked at 172,268 KiB RSS including
startup, independent checks and both backends. This is a validation
cost for eleven synthetic controls. The 74 focused tests covering these
profiles, the square passage, the opening calculations, the reader's
examples and the reporting protocol passed in 61.44 s. Ruff, focused
mypy, report indexes and offline comparative checks passed. Full-suite,
package, platform and remote CI evidence stays on the
[normal checkpoint route](../forgejo_receiving_2026_11_20.md).

## Decision still open

For [#180](../pending_proposals/dfnd_channel_wall_evidence.md#paired-lattice-decision),
retain the route, probe, endpoints and opening-specific intervals as
distinct evidence when discussing the morphology of a whole component.
These controls show why the location of confinement matters. They supply
no universal length threshold for a channel. The next transfer test is
a bent passage with an independently defined transverse section. A
neighboring arm crossing that section could offer an exit disconnected
from the route within the section. Require evidence of reachability and
keep unresolved sections visible. Public registration, the paired
lattice decision and wall atom roles remain open.
