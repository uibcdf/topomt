# Connected sections along a route

**14 December 2026 · [Forgejo #179](https://git.uibcdf.org/MolI/topomt/issues/179)
· [spatial step 4](spatial_characterization_itinerary.md#4-follow-a-corridor).**
The [registered control](../../docs/content/benchlab/synthetic/two_chamber_tube/aperture_protocol.md)
precedes the [measurements](../../docs/content/benchlab/synthetic/two_chamber_tube/apertures.md).
Both routes and the three-dimensional limiting radii were already known.
This experiment asks how much a probe center can move sideways from a
station. It changes neither DFND nor the public feature catalogue.

## What survived the controls

- The two four-ring geometries, with 16 or 20 sites, give 104 open
  sections and four covered planes. Area, centroid, equivalent radius,
  centered radius and widths agree between meshes within their enclosures.
  All three spacings select the second ring at 2.15 Å. The smallest
  positive area at a lower closure bound is $1.86506\times10^{-13}$ Å².
  These are the registered bounds, not consecutive floating-point probes.
- The 44-segment bend at 1.4 Å has **60 patches on 30 planes**. Each
  cut meets the route once. There are additional patches on 26 planes.
  At the midpoint with the shorter secant, pooling would add 7.88682 Å²
  to the selected 9.28396 Å². All 30 selected centroids lie in their
  own patches. Of 30 other centroids, 21 are blocked. In the separate
  U-shaped path test two crossings of one plane reach different patches.
- Both station grids give the same sampled extrema for a fixed span.
  Doubling the half-span moves the area minimum from station 4 to 6.
  The largest change at a fixed station is 0.18591 Å² at 9. The centered
  radius and smaller principal width have their sampled minima at 8
  for both spans. The selected centroid is up to 0.339 Å from the
  path point. Changing that point requires new segment and support
  checks. No minimum here certifies a continuous optimum or a junction.

## Construction and measures

The [runner](../../devtools/benchlab/aperture_study.py) authenticates the
protocol, source route archives and numerical models. Straight stations
are 1/24 of the full length apart, including both ends. The bend uses
$i/16$ for $i=1,\ldots,15$. Use exact segment fractions when available,
otherwise round to multiples of $2^{-44}$. Bound the resulting arc error
by $10^{-12}$ nm. Form the secant from the two bracketing stations,
clamping at the ends. Round each component in nm on a $2^{-30}$ grid,
reduce by the integer gcd and fix the sign. For the straight axis the
two spans give the same normal. The bend stores both normals. All
subsequent bounds apply to those **specific rational planes**.

The [plane solver](../../devtools/benchlab/aperture.py) cuts every
geometric hull edge and includes coplanar vertices. The hull is closed,
each atom expanded by the probe is excluded including contact. Use
[the planar partition](../../devtools/benchlab/crossing_area.py) to
assign integration triangles to connected free pieces of the entire
cut, keeping coincident projections once. Each point belongs to a
power cell where the smallest squared-distance margin determines
exclusion. In that cell a single projected disk suffices. Store every
patch with a free witness. The local integer index is meaningful only
in this cut. Locate the station and every path crossing by exact
incidence. A coplanar edge is flagged at its first endpoint. A blocked
station selects nothing even if another free patch exists. The
registered bend has no coplanar spans.

For an owned triangle let $y$ be the in-plane displacement from its
projected atom, $R^2$ the projected squared radius clipped below at
zero and $q=|y|^2-R^2$. Integrate over the free part. For two orthogonal
directions $U_i$, write $x_i=y\cdot U_i$. The planar divergences used
for area and moments are

$$
\begin{aligned}
\nabla\cdot\frac{qy}{2|y|^2} &= 1, \\
\nabla\cdot\frac{qU_i}{2} &= x_i, \\
\nabla\cdot\frac{q(x_iU_j+x_jU_i)}4 &=
x_ix_j + (U_i\cdot U_j)\frac q2, \\
\nabla\cdot\frac{qy}{8} &= \frac q2 + \frac{R^2}4 .
\end{aligned}
$$

The fields vanish on a nonzero circle. For zero radius use the full
triangle area. Integrate the remaining fluxes along the free portions
of straight edges. Subtract the last flux less $R^2 A/4$, multiplied
by $U_i\cdot U_j$, from the third to obtain the raw second moment.
Translate all moments to the station, accumulate per patch and account
for the basis norms. The widths $4\sqrt{\lambda_i}$ are diameters of
the uniform ellipse matching the covariance. They need not equal
chords or caliper widths. Analytic tests include a disk displaced
diagonally to exercise the mixed moment.

Verify centroid clearance with a coordinate enclosure. For a free
enclosure, locate a rational point in the same box on the section
plane. Convexity keeps its segment to the true centroid in the hull.
Return `inside`, `other_patch`, `blocked` or `unresolved`. The centered
disk radius is the least planar distance from the station to the
polygon boundary or an intersecting expanded ball. At excluded contact
this radius is a supremum. It supplies no optimization over centers.
The area-equivalent radius is $\sqrt{A/\pi}$.

The [straight reference](../../devtools/benchlab/aperture_study.py)
uses the largest projected corner disks of the original rings after
checking burial of added sites. For square half-side $a$ and
$a^2\le R^2<2a^2$, put $h=\sqrt{R^2-a^2}$. Subtract the circle
segment between the two axis intercepts in each quadrant. This gives

$$
A=4\left[a(a-h)-R^2\arctan\frac{a-h}{a+h}\right].
$$

The centered radius is $\sqrt{2}a-R$. The plane is covered for
$R^2\ge 2a^2$. Independent [box integration](../../devtools/benchlab/section_moments.py)
at depth 9 over the tight square of half-side $a-h$ encloses the
area and second moments. Require interval overlap for both widths.
The box estimates are coarser controls. The primary archive rounds
outward at 160 bits and enforces widths of at most $10^{-9}$ nm for
lengths and $10^{-12}$ nm² for areas. A missing positive area bound
or unmet precision stops the run.

The [downloadable reader](../../docs/content/benchlab/synthetic/two_chamber_tube/inspect_apertures.ipynb)
uses decimal arithmetic on the straight controls and all 144 atoms for
the bend disk check. At the midpoint it independently projects the PDB
and floods two grids from the station. Four-neighbor wholly free pixels
and eight-neighbor possibly free pixels give 9.2039 to 9.3663 Å² at
0.01 Å spacing. This floating-point diagnostic checks one patch. It
does not certify the topology of every cut. The analytic solver shares
the DFN planar partition.

## Next control

**Update, 14 December 2026.** The [four measured profiles](feature_depth_and_sections.md)
complete the localization checks below. The next feature review covers
single-opening concavities. Wall support remains open.

Before searching for a chamber boundary, register a uniform passage,
a taper and the [distal throat edit](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/window_sides.md).
Keep the opening, chamber window and local constriction separately
identified by independent supports. Repeat nested spacings and tangent
spans, include shifted stations and retain competing minima if their
order changes. Test the roles before proposing automatic labels. Leave
free-center disk optimization, disjoint volume bins, wall attribution,
both Y cuts and public delivery open. Discuss any physical conflict
before changing DFND.

## Replay and qualification

**Replay on 16 December 2026.** The integral for fully exposed
triangles changed at `f4be2c4`. Substituting just the previous
triangle routine reproduced the original straight controls and
the short-span midpoint of the bend exactly. Repeating all 108
straight cuts and all 30 bend cuts with the current integrator
tightened 12 and 350 rational intervals respectively. Every changed
area, equivalent radius, centroid coordinate and principal width
remains enclosed in its original interval. All other fields match
exactly. The combined replay took 100.45 s and peaked at 165,348 KiB
RSS on one CPU. The original files and digests remain fixed.
[Regression tests](../../tests/test_aperture_study.py) require
both containment and an exact digest of the current straight results
and midpoint record. Overlap alone fails the check.

Use a fresh task directory as `TMPDIR` with one CPU and one native
thread, 2 GiB address space and 300 CPU seconds per measurement.

```bash
python -m devtools.benchlab.aperture_study straight "$TMPDIR/apertures_straight_v1.json.gz"
python -m devtools.benchlab.aperture_study bend "$TMPDIR/apertures_bend_v1.json.gz"
python -m pytest --receptor=llm -q tests/test_aperture.py tests/test_aperture_study.py tests/test_crossing_area.py
```

On Ixtlilton in `MolI_dev@3.14` the straight replay took 6.89 s elapsed
(6.59 s user CPU, 154004 KiB peak RSS). The bend took 100.86 s elapsed
(100.06 s user CPU, 164260 KiB peak RSS). These are one-off BenchLab
measurements. The tests bind the archive digests and rerun the straight
measurements and one bend cut.

All 115 focused tests passed in 47.19 s elapsed with peak RSS of
349360 KiB. They cover the new sections and saved reader, crossing
areas, corridor and centering controls, route bounds, attribution,
documentation and reporting. Ruff, targeted mypy and both development
indexes passed. The strict single-worker HTML build took 64.62 s with
offline Conda extensions. All five downloads matched the sources and
the notebook reproduced its text and PNG byte for byte from those
files alone. The [normal validation cycle](../forgejo_receiving_2026_11_20.md)
retains the full suite, package and platform checks.
