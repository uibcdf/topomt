# How far must a path leave a transverse plane?

**16 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**
Freeze the predictions before measuring. Reuse the [side-window U](u_tilt.md)
at `80382f7`, the 1.4 Å probe and the same two terminal mouths. Keep all
100 atoms, with the exact received binary64 values in nm.

For each interior station $p$, normal $n$ and named opening $O$, find

$$
D(p,n,O)=\inf_{\gamma:p\to O}\max_{x\in\gamma}
\frac{|(x-p)\cdot n|}{\|n\|}.
$$

Require strict obstacle clearance. Keep a path in the original center
hull and stop at the first physical exit. The closed slab includes
both artificial planes. Neither creates an opening. At zero half-width
use the original section test. Handle an unattained infimum separately
from success at the threshold. Never confuse the infimum with path length.

## Inputs and predictions

Use both arms at 5.5, 6 and 7.5 Å with horizontal planes. At the left
5.5 Å station also use the earlier tilts of slope 1/16 and 1/4,
planes containing the y direction. Check all three destinations for
each of the eight trials. The following distances are nominal in Å.
Use actual coordinates for bounds. Write $h=\sqrt{3.28^2-1.5^2}$.

* Both upper mouths require a vertical excursion $12-z$ and can be
  reached exactly at this bound. Use the crossbar at 6 Å to change
  arms, following the two vertical center lines.
* At 5.5 Å the window requires rising strictly above $3+h$. At
  7.5 Å the left station must descend strictly below $9-h$ to
  cross the central row. The remaining horizontal window queries
  have a path at zero. Use the [proved wall coverage](u_sections.md)
  and check explicit free polylines.
* With slope $m>0$ use the unnormalized offset
  $t=z-5.5-m(x+4.5)$, then divide absolute offsets by
  $\sqrt{1+m^2}$. The rightmost free coordinates of the left
  and right terminal openings approach $-h$ and $9-h$ from
  below. Contact is excluded. Approach each bound via the 6 Å
  crossbar and a vertical segment.
* At slope 1/16 the window remains reachable at zero. At 1/4 the
  slab must extend below the tangent to the central pair. Check
  complete coverage across the width at the tangent abscissa and
  a feasible path just below that tangent.

## Independent measurement

Measure from the model and original strict DFN, withholding these
predictions. Bisect monotone reachability from zero to a slab covering
the hull. Require a bracket at most $10^{-9}$ nm wide per destination.
Retain actual opening IDs for every reachable part. Compare original
parents, patches and openings with the frozen study using both strict
clipping backends on one mesh. The experimental slab calculation runs
in Python on that common geometry.

Check zero using planar connectivity. Check both ends of each positive
bracket by restricting the verified 3D power cells, retaining every
edge portion inside the slab and reconstructing connectivity on its
two caps. Compare the free partition, station memberships and reached
physical openings. Check exact horizontal terminal thresholds as well.
Do not infer attainment from narrow brackets. Test accidental counting
of artificial caps, strict tangency and normal scaling. Run sequentially
on one low-priority CPU with bounded resources. Review disagreement
before changing DFND. No new catalogue rule follows from this experiment.
