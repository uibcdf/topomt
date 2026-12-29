# Can the local shape of an open feature predict trapping?

Use the [parent observations](parent_shape_observations.md) on the
stepped floor and the transitional cut. Hold the original course
fixed while increasing the probe radius. A shape observation always
refers to the course measured at 1.4 Å. Do not transfer that label
to a new component at a larger radius.

## Predictions before the DFND replay

Write $P=3.125$ Å for the lattice spacing, $H=5P$ for the height
of the upper hull plane and $d$ for half the captured probe radius.
Use the original binary coordinate and radius values in the checks.
All centers below have $z=H-d$.

| Case and location | $x/P$ | $y$ | Original observation | Prediction |
| --- | ---: | ---: | --- | --- |
| Step, shallow | −2.5 | $d$ | Groove candidate | At 3.90 Å an inclined exit survives after the vertical path closes. |
| Step, gap | 0 | 0 | Unresolved | At 4.39 Å a sideways step and vertical exit survive after the vertical path closes. |
| Step, deep | 2 | 0 | Cleft candidate | Same access as at the gap. |
| Step, deep | 2.5 | 0 | Cleft candidate | Open at 4.55 Å, enclosed at 4.58 Å and excluded at 4.625 Å. |
| Transition | 2 and 2.5 | 0 | Unresolved | Repeat the two deep outcomes on the same positions. |

For every anchor also check access at the original radius. At the
shallow, gap and deep integral positions, sample a radius above the
fit limit to distinguish loss of fit from loss of exit. Retain the
individual readings, support identities and uncertainty in each
observed interval.

## What would establish the result?

1. Before reading the new DFND results, certify the limits for
   local fit, vertical travel and escape by any route using the
   original atom balls and the finite hull. Verify the whole straight
   strip $-4P \le x \le -P/2$ at $y=d$ on the shallow step, and
   $0 \le x \le 4P$ at $y=0$ in both systems. These intervals must
   belong to the saved courses. Keep the original observation gaps.
2. Find the length on each strip where some probe fits but cannot
   escape. Compare the two deep profiles across systems. Distinguish
   the fraction of course length from any claim about volume.
   Require positive clearance everywhere, including at the hull.
3. Test the public fixed-position and route queries against these
   predictions. Verify direction, limiting source atoms and the
   original mouth at the captured radius. Compare the wet and dry
   evidence and registered features before and after the reads.
   Require consistent results with SciPy/Qhull and the strict
   Python and Rust backends. Stop on a scientific discrepancy.
4. Keep the folded corner and the partly covered groove as scope
   controls. The former lacks a verified transverse width. The
   latter has a station and a detour. Neither supplies these planar
   strips. No procedure here assigns a new feature or renames a
   parent. Review that decision separately under
   [#178](https://git.uibcdf.org/MolI/topomt/issues/178).
