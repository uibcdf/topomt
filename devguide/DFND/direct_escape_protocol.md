# Can inexpensive straight exits help distinguish lateral confinement?

**16 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**
Fix the points and tests before running. Preserve each control's coordinate
frame. Use the received atom radii plus the probe radius. Require the
center to start free and strictly inside the convex center hull.

Test the six signed coordinate rays and all eight closed octants from
each point. Certify the entire unbounded set only if its distance
to every center strictly exceeds the expanded radius. The first hull
crossing is then clear. Count each certified octant as a lower bound of
one eighth of all directions. A failed test is inconclusive. Keep every
direction and sign. A ray itself has zero solid angle.

| Model | Fixed supports and predictions |
| --- | --- |
| [Two lattices](lattice_exposure.md#short-entrances-and-a-broad-interior), 0.4 Å | All twelve inner lines per lattice at −7.25, −5.75 and −5.4 Å. Use −2.75 and 0.75 Å in the two other coordinates. Include the common reference at (−1, −1, −1) Å. Expect two axial rays inside each walled entrance and at least the positive octant at −5.4 Å and the reference. Check whether the earlier transverse links already produce a signal. |
| [Nine square prisms](square_window_passage.md), 0.4 Å | On each axis take heights k × 15/16 Å for k = 1 through 15. Both terminal rays should pass throughout. Compare the transverse rays with the independent lateral opening interval. All octants contain end atoms even on open sections. |
| [Tube and groove](passage_banks.md) | Reuse the seven fixed stations at each of their two radii. No lateral ray can pass the tube wall. The groove has at least the upward ray. |
| [Window U](u_departure_protocol.md), 1.4 Å | Use the six distinct horizontal stations. Compare +x with the checked zero-departure side paths. Preserve the upper terminal direction separately. |

Recompute every decision with exact arithmetic and compare with a batched
NumPy calculation. Reject disagreement. Time only the latter on resident
arrays with one worker after warm-up. Use nine repeats of ten calls per
model and report the median per call. Include preparation and checking
in the whole-run measurement. Do not use station counts as volume weights,
fit a threshold to these examples or change DFND or Topography.
