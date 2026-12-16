# Can projected wall area identify confinement?

**16 December 2026 · [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180) ·
[BenchLab notebook](../../docs/content/benchlab/synthetic/square_window_passage/inspect_boundaries.ipynb)**

A narrow tube, an open trench and a passage between obstacles can all
have more wall than opening. Keep the areas and their orientations as
shape measurements. To decide whether a probe can leave a route sideways,
retain the location, direction and connectivity of the openings. The
[paired prisms](../../docs/content/benchlab/synthetic/square_window_passage/index.md)
give an exact counterexample to any rule based solely on the global
distribution of surface normals, even if we measure every direction.
The [section study](section_openings.md) now checks the opening filters
and the [cube study](angular_access.md) separates the probe's size,
the fraction of open sky and the arrangement of escape directions.

## A decision to test on held-out routes

1. Fix the steric model, probe, wet component, transit path and its
   two terminal openings. Verify positive-clearance transit. Distinguish
   a route to another arm from a direct lateral opening. A single
   opening or a closed cavity poses a different question.
2. Along the route, choose a transverse plane or a slab of stated
   half-width. Retain the local tangent, physical scale and tested
   interval. First test which **free patches** of the original hull
   intersect that support. If none does, the support offers no local
   escape. Keep terminal patches in this test. An extended terminal
   can also be reached sideways.
3. If there is a candidate patch, a clear path from the station to it
   certifies local access. With no witness, check connectivity within
   the support when warranted. A disconnected patch gives no such exit.
   When the check stops early, keep the result unresolved. Preserve
   the [turn and missed direction controls](route_escape.md).
4. Report the contiguous lengths with a proved lateral barrier, the
   stretches with lateral access, and unresolved intervals separately.
   Point samples alone do not establish a continuous length. A route can
   have a confined rim and a broadly permeable interior. Record changes
   with probe radius only on corresponding supports.

A candidate criterion for **sustained confinement** is an interior
through-route with a lateral barrier over a stated length and transverse
scale. For **exposed transit between obstacles** look for sustained,
broad side access through the interior. A single pinhole or a third
channel arm would be weak evidence for this second interpretation.
Where these regimes alternate, describe them by stretch. Test the length
relative to probe diameter, sensitivity to the section and the width
of accessible exits on independent controls before adopting any cutoff.
The existing [lattice controls](confinement_and_percolation_review.md)
already defeat a rule based on one enclosed probe diameter anywhere.
The morphological distinction remains open. The public topological
families, including `Percolating`, and the default DFND calculation are unchanged.

## Three different observables

Let the boundary of a free region consist of exposed expanded-ball
patches $W$ and free hull patches $H$. Shared edges have zero surface
area. Below the same letters denote the respective areas. Use all
physical openings owned by this region, including any without a registered
mouth. Measure the limiting **center**, with area in nm² internally.
The [atomic contact area](wall_sections.md) answers a different question.

- **Wall fraction** $f=W/(W+H)$ equals one minus the
  [open share](../../docs/content/benchlab/synthetic/surface_groove/opening_shape.md).
  Pool areas before dividing. For nonnegative intervals with a positive
  total lower bound use $[W_-/(W_-+H_+),W_+/(W_++H_-)]$.
  A zero total has no fraction. In a band count only the original
  boundary. Internal cuts add no area. A boundary-only band still
  contributes to the total.
- **Orientation** $P_S(u)=\int_S |n\cdot u|\,dA$ for a unit vector $u$
  counts all layers, even when their projections overlap. For a planar
  patch this is just $A|n\cdot u|$. Use its actual free area on a hull
  triangle. Internal Delaunay faces and entire blocked carrier triangles
  cannot substitute for the curved wall. Preserve $P_W$ and $P_H$ alongside
  $P_W/(P_W+P_H)$. This ratio is even in $u$.
- **Visibility** fixes a free point $p$ and asks which boundary is
  reached first in each signed direction. Each direction either hits
  a wall or leaves the hull. For solid angle, a visible surface element
  contributes $|n\cdot u|\,dA/\|x-p\|^2$ with $u=(x-p)/\|x-p\|$.
  Occluded elements contribute zero. Our maps sample the full sphere
  directly. The observations estimate angular fractions at a point.
  They carry no volume weight or random-walk probabilities.

Two useful identities follow from geometry. Signed flux across the
whole closed boundary vanishes. When opening normals all face the same
way along $u$, $P_W(u)\geq P_H(u)$ by the triangle inequality. The
projected wall share is then at least one half even for a shallow open
depression. Also, the average of $|n\cdot u|$ over uniformly distributed
directions is $1/2$. Thus
$\langle P_W\rangle/(\langle P_W\rangle+\langle P_H\rangle)=W/(W+H)$.
Averaging individual ratios would give a different statistic.

## What changes with scale and position?

The [area protocol](../../docs/content/benchlab/synthetic/square_window_passage/wall_fraction_protocol.md)
uses two 3 Å grids. The middle 6 Å combines two adjacent bands of the
original grid. The middle 3 Å uses one shifted band. The numbers in
each pair put the gap near the exit first, then at the center.

| Probe (Å) | Whole wall (%) in either | Middle 6 Å (%) | Middle 3 Å (%) |
| ---: | ---: | ---: | ---: |
| 0.20 | 56.24 | 66.11 / 36.05 | 97.72 / 0.00 |
| 0.40 | 51.98 | 64.52 / 39.82 | 99.95 / 2.01 |
| 0.55 | 47.65 | 63.19 / 42.14 | 100.00 / 12.02 |

The same midpoint stays laterally blocked in the first prism and
open in the second at all three radii. Both retain three openings.
The global wall fraction crosses 50% because the exposed wall area
falls from 71.96 to 39.54 Å² while free hull area falls from 56.00 to
43.43 Å². At 0.40 Å the successive extensions from 0 through 7 give
18.55, 23.62, 30.21, 39.15, 51.98, 71.90, 96.73 and 99.11%.
Absolute wall area peaks at five added layers. The final two additions
close windows while hiding previously exposed sphere patches.

In the wider controls, the well, groove and narrow tube at 1.4 Å
have whole wall fractions of 58.66%, 62.87% and 98.81%. The regular
and displaced lattices at 0.4 Å give 68.56% and 68.88% with 49
physical openings each. Their public families differ. Keep both
remnants of the well separate at 2.2 Å. The archive contains eleven
whole-parent measurements from ten previously checked inputs.

## What changes with direction?

In the two prisms, every gap repeats the same pair of half-layer
surfaces up to translation. Permuting the gaps preserves the full
normal distribution. The [directional study](../../docs/content/benchlab/synthetic/square_window_passage/directions_protocol.md)
checks the three axes and their body diagonal on the pair. It checks
the three construction axes on the well, groove and tube. The table
gives projected wall / opening area in Å², rounded to three decimals.

| System | Probe (Å) | x | y | z |
| --- | ---: | ---: | ---: | ---: |
| Either prism | 0.4 | 26.887 / 24.075 | 26.887 / 24.075 | 28.347 / 0.313 |
| Well | 1.4 | 39.516 / 0.421 | 39.461 / 0.128 | 85.726 / 82.495 |
| Groove | 1.4 | 77.201 / 0 | 139.045 / 0 | 154.448 / 148.615 |
| Narrow tube | 1.4 | 25.543 / 0.007 | 21.402 / 0.010 | 8.330 / 0.458 |

The prism wall shares are 52.76% across, 98.91% along the axis
and 47.39% on the diagonal. The z shares of the well and groove
are both 50.96% to two decimals. Yet the groove has 1.80 times as
much projected wall along y as along x. The well has nearly equal
values. Along the two known construction axes this is a useful
shape contrast. An arbitrary in-plane basis can obscure it. There
is no general pocket or groove classifier here.

## What can be seen?

At the paired prism midpoint the fine grid finds 200 and 5,440 direct
exits in 8,192 directions. The free-volume centroid moves from 10.924 Å
to 7.500 Å along the axis. From these two origins the counts become
5,376 and 5,440. A centroid tends to follow the wide part in this
pair. In other cases it can lie [inside an obstacle](../../docs/content/benchlab/synthetic/surface_groove/opening_shape.md).
Check clearance and region identity before choosing an origin.

The well and groove both allow upward escape at all seven matched
positions. Across these stations the fraction of sampled directions
that leave varies from 39.09 to 45.32% in the well and from 44.84 to
45.10% in the groove. The ranges overlap. Only the groove has the
separate continuous roof proof on its specified span. Neither case
traps the probe on the previously checked upward radius sweep.

The fine and coarse grids both miss **all** exits from the tube
centroid. Separate axial tests pass in both directions. The
[cylinder check](../../tests/test_boundary_projection.py) proves
positive angular width using the molecular reader's exact radii. A
cylinder of radius 0.001 Å clears every expanded atom. All hull points
are less than 11 Å from the centroid in z, so directions with transverse
slope below 1/11,000 about either pole remain free to the hull.
At the seven fixed tube path stations the six axis tests and both
grids find no exit. The verified through-path bends.
The shell origin has 58 direct exits on the fine grid at 1.4 Å
and zero at 3 Å. The [separate cover](../../docs/content/benchlab/synthetic/origin_access_brackets.md)
establishes closure at 3 Å. Sampling alone cannot establish it.

## Calculation and cost

The [projection integral](../../devtools/benchlab/boundary_projection.py)
uses checked power cells of a single finite component. In each cell
only its own ball can limit the center. Split through the ball center
$c$ by the plane perpendicular to $u$. On the half with
$\sigma(x-c)\cdot u\geq0$, the unit normal of the free region on the
sphere is $(c-x)/R$. It has signed projection of sign $-\sigma$.
The flux of constant $u$ across the closed half cell is zero. Thus the
absolute spherical contribution is $\sigma$ times the signed flux
on **all** its planar free parts, including the cut. Integrate these
areas outside their disks with rational predicates and outward bounds.
Only real hull facets contribute to $P_H$. Check signed flux balance,
cell coverage and the axis bounds
$S\leq \sum_i P_S(e_i)\leq \sqrt{3}S$ for each surface.
The two-layer analytic shadows, oblique sign reversal and scaling
supply additional tests.

Both archives are reproducible from the repository root. Use fresh
scratch for the outputs, one low-priority worker and single-threaded
numerical libraries. Compare the data independently of versioned
attribution. The directional study reads the committed fraction archive.

```bash
python -m devtools.benchlab.wall_fraction "$T/wall_fraction_v1.json.gz"
python -m devtools.benchlab.directional_study "$T/directions_v1.json.gz"
python -m pytest --receptor=llm tests/test_wall_fraction.py tests/test_boundary_projection.py
```

On Ixtlilton the 13 prism profiles with two grids and the archived
controls took 70.11 s and peaked at 169,152 KiB RSS. The five projected
systems, sight lines and two shell views took 154.89 s and peaked at
327,952 KiB. These are reference runs with input receiving, independent
checks and Python startup. Do not infer the cost of a dot product or
a production detector from them. Reuse existing areas when available.
Keep dense sampling and exact projection off the routine path while
testing the cheaper opening-support filter under #180. Full-suite,
package and platform checks follow the [normal checkpoint](../forgejo_receiving_2026_11_20.md).

The local checkpoint passed 88 focused tests covering the two studies,
wall sections, both square-window records, direct and transverse exits,
opening shapes, reader examples, reporting and comparative findings.
Repository Ruff and formatting, focused mypy and both offline indexes
passed. The notebook ran separately in a fresh kernel. The strict
one-worker HTML build used the [temporary documentation imports](documentation_checkpoint.md)
and source `0e726ec`. The site check covered 468 pages and 168,193
local links. The three new downloads matched their sources byte for byte.
This was a local build with notebook execution disabled in Sphinx.
