# Which aperture belongs to a passage?

Freeze this control before measuring transverse profiles. Use the
[straight study](axial_path.md) and the [widest bend](opening_points.md)
with the original closed center hull and strict atom exclusion.
Earlier connectivity and bottleneck results are known.

- Axial archive SHA-256 `b38658ed1e55b509da07f9eb1433e7ca480e3fb7431d654eaef6c3ea05bd4fb4`
- Bend archive SHA-256 `425444c32c2ecf4b07d52ddc56b60295b76c1a4064814fed8bb9e4b77e7b8c1c`

## What counts

Intersect the **whole** hull with a plane through the station.
Keep each connected free patch separately. Identify the patch of
the station and retain any other patches. A blocked station has no
selected patch. Check each candidate centroid before treating it as
a free point. Measure area, area centroid, equivalent circular radius
and two widths. Use the full diameters of the uniform ellipse with
the same covariance, four times the square roots of the eigenvalues.
They describe spread. Also measure the disk centered at the station
limited by the boundary and projected expanded spheres. Do not call
this a largest disk without a separate argument. Store outward
intervals, with widths at most 1e-9 nm or 1e-12 nm² for the reported
lengths and areas. Retain unresolved cases.

## Controls and predictions

1. Test a rectangle, a removed disk, disconnected corners, a blocked
   center and an oblique section with known moments. Reverse the normal.
2. Use both four-ring controls on both meshes and all three registered
   radii. At 2.15 Å use the full 15 Å axis with nested intervals of
   2.5, 1.25 and 0.625 Å. Compare secants extending 1.25 and 2.5 Å on
   each side, truncated at the ends. At the two closure probes retest
   the second ring. In the closed state this is a diagnostic plane
   through a blocked point. Expect identical results across meshes,
   widths equal by symmetry and the centroid on the axis when open.
   Use the four corner disks to derive an independent analytic area.
   Check second moments by independent box integration. Expect a
   positive sliver at the lower bound and complete coverage at the upper.
3. For the checked 44-segment bend at 1.4 Å use interior stations at
   eighths and sixteenths of its length. Pair half-spans of 1/16 and
   1/8 of total length at the same stations. Measure along the actual
   polyline and record rounding in the station and normal construction.
   Retain every other intersection of the original curve with the
   section plane and its patch identity. Check whether summing the
   whole plane would change the interpretation. Report sensitivity
   to spacing and tangent scale without treating a sampled minimum
   as the global throat. A reversed normal must preserve the section.

Stop and discuss any discrepancy with the independent geometry before
changing DFND. Start with a single section. Use one idle-priority CPU,
one native thread, 2 GiB address space and at most 300 CPU seconds per
stage. Keep these as BenchLab measurements.
