# What does an aligned fragment occupy?

**Study protocol, 26 December 2026.** Baseline `63d246db`,
[Forgejo #39](https://git.uibcdf.org/MolI/topomt/issues/39).
The [resident measure](resident_pose_evaluation.md#what-the-tube-measures)
answers a question about DFND carriers. Test a complementary definition
before considering a public change. Keep detection, registered supports,
the G3 observable and all earlier receipts intact.

## Freeze the spatial question

Let $D$ be a bounded spatial region in the aligned reference frame.
Select it before inspecting poses. Here it is the original reporting
domain, optionally intersected with a fixed box. Keep its planes in
physical coordinates across equivalent representations. The supported
domain can come from a justified feature cut. A box supplied for a
comparison has no automatic ownership by a feature.

Use $A$ for the union of the original reference balls and $B$ for the
union of all pose balls, both at their unexpanded radii. Set

$$E=D\setminus A,\qquad W=|B\cap E|,\qquad
f_\mathrm{space}=W/|E|,\qquad f_\mathrm{pose}=W/|B|.$$

The first fraction measures how much space the participant fills. The
second measures how much of the participant lies in that space. Count
intersections within each union once. Reconcile the entire pose volume
as $W+|B\cap D\cap A|+|B\setminus D|$. The middle term measures steric
overlap inside the window. Outside takes precedence elsewhere. A sphere
whose center lies outside can contribute a cap inside. Keep historical
frame, pose, atom identities and domain separate. A change in the
reference requires a fresh measurement even on the same window.

Equality of $D$ and of the two ball unions up to zero volume implies
equality of these observables regardless of the subdivision. Inserting
a contained atom can still change a newly computed center hull if its
center lies outside the old hull. Freeze the domain itself. A different
alignment, window or division between features changes the question.

## Controls declared before execution

* Use [the tube](../../docs/content/benchlab/synthetic/two_chamber_tube/input_v1.json)
  and [the four buried sites](../../docs/content/benchlab/synthetic/two_chamber_tube/core_field_input_v1.json)
  with a 0.215 nm probe and x = 0 cut. Check both half-boxes against
  the analytic lens construction in the [chamber protocol](resident_pose_evaluation.md#chamber-and-reuse-protocol).
  A ball of radius 0.1 nm on the cut contributes two hemispheres.
  Displace it along x by half its radius and check cap volumes. Check
  the same formulas at the shifted throat x = 1/32 nm. Sum the occupied
  and reference volumes separately. Compare the public parent with the
  fixed box on both meshes. Also add one radius 1/16 nm ball inside an
  end atom, displaced by 1/8 nm outwards. Check the frozen box against
  a rebuilt center hull.
* Use the six-atom [gates](swept_volume.md#six-atom-results) at 1.4 Å.
  Check reflection in x and disjoint half-hull accounting. Independently
  test three diagnostic balls of radius 1/1024 nm. One lies exclusively
  within the left probe sweep at (−3/8, 0, 1/8) nm. One lies in both
  sweeps at (0, 0, 101/512) nm. One at the origin is outside both sweeps.
  Verify the entire balls against the received hull and all atoms, then
  certify reach or exclusion using strict center witnesses and bounds.
  Check each region against its registered owner. A spatial split at
  x = 0 cannot stand in for this reach test.
* Check empty and covered domains, balls that intrude from outside,
  duplicate and overlapping pose balls, containment, tangency, atom
  order, identical integers in separate ID spaces and reversed pose
  order. Treat zero denominators as undefined and numerically undecided
  bounds as unresolved. Require overlap with independent analytic
  intervals. Width must not exceed $10^{-12}$ nm³ or $10^{-12}$ for
  fractions, and $10^{-9}$ times the lower endpoint for positive results.
  Keep any existing adaptive sweep enclosures at their own accuracy.

The controls use a single nonperiodic aligned frame, exact received
numbers in nm, SciPy/Qhull for DFND and one Python worker. Test
quantities under nm and pm defaults. Keep the independent fixed-domain
calculation free of tetrahedron IDs, carrier classes and pose-dependent
domain selection. Resolve any scientific conflict with the maintainer
before changing feature semantics.
