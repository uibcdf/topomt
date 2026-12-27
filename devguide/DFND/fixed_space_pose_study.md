# What does an aligned fragment occupy?

**Study protocol, 26 December 2026.** Baseline `63d246db`,
[Forgejo #39](https://git.uibcdf.org/MolI/topomt/issues/39).
The [resident measure](resident_pose_evaluation.md#what-the-tube-measures)
answers a question about DFND carriers. Test a complementary definition
before considering a public change. Keep detection, registered supports,
the G3 observable and all earlier receipts intact.

**Recommendation for review.** [Use a fixed window for a spatial
comparison](#which-question-does-the-user-want-to-answer) and ask
separately which probe bodies can reach the occupied space. In the tube
the whole sphere is reachable even where part of it lies in dry cells.
In the gates the same spatial fill admits three different reach answers.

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

## Additional control selected after the first replay

The first tube pose lies on the axis. To test whether the numerator
can also change, screen for a positive-volume part of a dry tetrahedron
inside a probe from the left chamber. This is an exploratory control
chosen on the buried-site mesh. Before measuring either numerator,
freeze a 0.1 nm ball at (−19, 17, 1)/64 nm and a probe centered at
(−20, 10, 0)/64 nm. Check a clearance path from the axial core, inclusion
of the entire ball in the probe and box, and a sub-ball with center
(−19, 22, 1)/64 nm and radius 1/64 nm inside both the ball and the
dry simplex on atoms 2, 3, 7, 12. Use exact inequalities for each
facet. Expect a strictly smaller resident numerator on this mesh and
an unchanged fixed-window numerator.

## How the calculation works

The [developer calculation](../../devtools/benchlab/fixed_pose_space.py)
keeps the input model and the complete pose. Its domain key records the
sorted, declared half-spaces in nm. Redundant planes can give different
keys for geometrically equal windows. Matching keys alone say nothing
about atom identity, alignment or completeness of the selection.

For a set of balls $X$, integrate $F_D(X)=|D\setminus X|$ on its
clipped power cells. Verify that their rational volumes sum to $|D|$.
Use oriented triangle flux with interval bounds on each cell. Then
$W=F_D(A)-F_D(A\cup B)$ and $|D\cap B|=|D|-F_D(B)$. Use a separate
enclosing box for the entire pose. Exact containment and separation
predicates avoid subtracting near-equal intervals in simple cases.
Keep an unresolved denominator explicit if a positive lower bound
cannot be proved. The calculus shares interval primitives with other
BenchLab studies. The sphere, cap and lens formulas supply separate
checks of the results.

## Tube results

For a sphere of radius 1 Å the following are rounded volumes in Å³.
`G3` covers the channel's resident tetrahedra and `fixed` covers the
original box. The sphere lies wholly within the empty box in every row.

| Mesh and position | G3 empty | G3 occupied | G3 filled | Fixed empty | Fixed occupied | Fixed filled |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original, axis | 372.494109 | 4.188790 | 1.12453% | 372.494109 | 4.188790 | 1.12453% |
| Buried sites, axis | 305.993913 | 4.188790 | 1.36891% | 372.494109 | 4.188790 | 1.12453% |
| Original, wall | 372.494109 | 4.188790 | 1.12453% | 372.494109 | 4.188790 | 1.12453% |
| Buried sites, wall | 305.993913 | 3.524606 | 1.15186% | 372.494109 | 4.188790 | 1.12453% |

The four buried balls change the tessellation while preserving the
physical union. The [earlier dry subtotal](resident_pose_evaluation.md#what-the-tube-measures)
accounts for the denominator. Near the wall, a direct surface integral
of the pose ball on the dry simplices gives **0.664184 Å³**, or
**15.8562%** of the ball. Adding this volume to the resident numerator
recovers the analytic sphere. This check uses the same cell labels
and face integral but bypasses the power partition. The strict probe
witness above covers the entire sphere, including the part in dry cells.
This is a local reach certificate. The depth-six enclosures for the
whole sweep remain broad, about [219.61, 340.27] and [247.20, 334.51] Å³.
Their overlap cannot establish equality or a precise filling fraction.

* On both meshes and the shifted tube, a centered sphere divides 50/50
  at the throat. Moving its center by half a radius to the right gives
  **15.625% left and 84.375% right** of the pose. The empty halves
  have different volumes on the shifted tube. Add volumes before
  dividing by the common denominator.
* The contained end site changes a rebuilt center hull's empty volume
  to **388.980014 Å³**. Keeping the original box gives **372.494109 Å³**.
  Fixing only the atoms' physical envelope is insufficient.
* In the separate single-sphere lens control, 18.75% fills empty space,
  31.25% overlaps a reference ball inside the window and 50% lies outside.
  The three fractions exhaust the pose even with its center on the cut.

## Does a partition in space identify the pocket?

In `separated_gates` the fixed hull has **72.605135 Å³** of empty
space. Each diagnostic ball of radius $t=1/1024$ nm fills about
$3.901115\times10^{-6}$ Å³ and sits entirely in that space. The
small radius makes strict geometric certificates possible. These balls
represent test volumes, with no ligand chemistry implied.

Let $b$ be the positive y coordinate of the central pair, $c$ the
maximum z coordinate, $r$ the common atomic radius and $p$ the probe
radius. A center in the hull lies within squared distance
$x^2+b^2+c^2$ of the nearer central atom. A free center requires
$x^2>(r+p)^2-b^2-c^2$. This keeps centers on separate sides for both
probes. We map free centers to the two registered components with the
strict anchor locator.

At 1.4 Å, a probe centered at the left control covers its ball. A
right-side center is too far away. Reflection gives a right-only
control. The **entire** ball at $(0,0,101/512)$ nm lies in each of
the two free probes centered at $(\pm35/256,0,101/512)$ nm, with a
free segment to the corresponding side control. At the origin even
the nearest possible reaching center would have to be within $p+t$
of the origin. Since $(p+t)^2+b^2<(r+p)^2$, one of the two central
atoms would block it. Both balls on the midplane split exactly 50/50
by space, despite opposite reach results.

As an additional control at 1.6 Å, $(r+p)^2-b^2-c^2>(p+t)^2$,
so neither midplane ball can
be touched. The side controls still fit. The public overlap enclosure
has positive lower bound at 1.4 Å (depth 9) and exact zero at 1.6 Å
(depth 6). For the pose formed by **all four disjoint balls**, these
witnesses and exclusions give the following shares of the full pose.

| Probe | Left/right spatial split | Left only | Right only | Shared | Neither | Reached by at least one |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 1.4 Å | 50/50 | 25% | 25% | 25% | 25% | 75% |
| 1.6 Å | 50/50 | 25% | 25% | 0% | 50% | 50% |

These shares follow from equal volumes with certified reach for each
whole ball. The public sweep describes the reference alone. It does
not yet integrate a general pose against several sweeps.

## Which question does the user want to answer?

1. **How full is the registered resident support?** Keep the current
   G3 definition and its explicit handling of shared carriers. Compare
   it on the same occurrence and support.
2. **Where does a pose lie, and how much space does it fill?** For
   comparisons, agree on $D$ in advance and retain its frame, planes,
   source and rationale. Return both fractions, the raw volumes and
   the balance of clash and outside. A window can be a region of
   interest even when attribution to a feature is unavailable.
3. **Which feature can reach that part of the pose?** For each selected
   parent $i$, use its strict center region $C_i$ and the physical
   reach $S_i = D \cap H \cap \bigcup_{x\in C_i} B_p(x)$ for reporting
   hull $H$. Restrict attribution to a common hull or explicitly record
   any part outside the assessed hull as unevaluated. Partition
   $B\cap E$ by the set of covering parents. Distinguish
   exclusive, shared, unreached by this selection and unresolved
   portions. Count shared volume once. A lack of evidence is unresolved.
   For additive chambers, cut the parent's reached space at the agreed
   spatial boundary. Sweeping separately from each chamber's centers
   can cover the same points twice.

The [pose reach study](pose_reach_study.md#results) now answers the
third question for the four-ball control and two partial intersections.
The [joint bounds](pose_reach_mixed.md#results) also cover simultaneous
partial reach by three pockets with shared and unreached portions.
They retain an explicit unresolved outcome at a limited budget. A
public method needs a separate decision under
[#39](https://git.uibcdf.org/MolI/topomt/issues/39). Keep automatic
ownership and subpocket ranking pending.
Reach of a spherical probe alone establishes neither ligand entry nor
binding affinity.

## Reproduction

Protocol `cc1d661b`, developer tool and [controls](../../devtools/tests/test_fixed_pose_space.py)
`98a69b92`. In `MolI_dev@3.14` on Ixtlilton, run sequentially with one
CPU and single-threaded numerical libraries.

```bash
python -m pytest --receptor=llm devtools/tests/test_fixed_pose_space.py \
  tests/test_swept_volume.py tests/test_feature_pose.py \
  tests/test_chamber_pose.py tests/test_feature_pose_evaluator.py
```

The 52 cases passed in 126.11 s with peak RSS 313,920 KiB for the
test process and its launcher. The tool recalculates the power diagram
on the entire window, even for contained sites. In one diagnostic
run, timing `fixed_pose_balance` after loading the reference for
the axis then the wall gave 0.184 and 0.138 s on the original tube,
2.391 and 2.277 s on the buried mesh. Treat these as synthetic costs.
Repeated use on larger inputs would need a reusable reference and
separate measurements. No protein, trajectory or third-party benchmark
was run.
