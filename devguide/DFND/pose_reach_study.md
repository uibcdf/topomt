# Which pocket can reach the occupied volume?

**26 December 2026, [#39](https://git.uibcdf.org/MolI/topomt/issues/39).**
Extend the [fixed-window experiment](fixed_space_pose_study.md) at
`e2966776`. Keep the public G3 definition and the registered DFND
components intact. This developer study asks for the share of a given
pose reached by probe bodies from each selection of parents.

**Finding.** At 1.4 Å the two pockets each reach 90.766% of the
middle ball. They cover it completely and share 81.532%. At 1.6 Å
the reached portions are disjoint. One cut chosen from the source
geometry resolves the ambiguity left by the individual volumes.
See the [results](#results) and [limits](#scope-and-decision).

## Controls before integrating the pose

Use the original six-atom `separated_gates` input, its received radii
and coordinates, one fixed frame, shared faces, positive-area dry
adjacency, SciPy/Qhull and a single worker. The initial inspection
of DFND's source bounds found witnesses near the upper hull edge.
Freeze the following tests before measuring the intersection volumes.

* Recover the [four-ball partition](fixed_space_pose_study.md#does-a-partition-in-space-identify-the-pocket)
  at 1.4 and 1.6 Å from the selected features. Supply neither the
  witnesses nor the expected assignment to the estimator. Reverse the
  input order and select just one pocket. An exclusive assignment
  always refers to this selection. Check nm and pm unit policies.
* Put a ball of radius $t=1/128$ nm at $q=(1/64,0,11/64)$ nm.
  Check independently that the positive-x pocket covers all of it
  and the negative-x pocket covers a lens at 1.4 Å. At 1.6 Å expect
  a lens on the positive side and no reach from the negative side.
  Compare every share to the analytic volume, including the portion
  outside both sweeps. Require enclosure and width below $10^{-8}$
  of the pose for this control. Verify a missed precision request.
* Repeat a ball, overlap two balls, and clip at a spatial plane.
  Exclude steric clash and the portion outside the reporting window
  from the volume to assign. Include an empty window. Verify that a
  multiply reached volume counts once even for three parents. Refuse
  a mismatched reference, duplicate owners and invalid budgets.
* Check a [wall placement](fixed_space_pose_study.md#tube-results)
  that extends into dry cells. A valid source probe contains the
  complete pose on both meshes. Any contrary bound needs review.
  Incomplete classification must remain visible.

## Independent lens construction

Write $b,c,r$ for the gate dimensions and atom radius as in the
[gate proof](fixed_space_pose_study.md#does-a-partition-in-space-identify-the-pocket).
Reflect the queried side to positive x. Set
$g=\sqrt{(r+p)^2-b^2-c^2}$ at probe radius $p$. The point
$w=(g,0,c)$ is on the hull edge. The central pair is tangent there.
Check that the four end atoms have strict slack and points just
farther along the edge belong to the expected parent.

For any admissible center $v=(x,y,z)$ on that side, $x>g$ and
$$x^2-g^2 \ge c^2-z^2+2b|y|-y^2.$$
For any target $u$ in the ball choose $k$ with
$0<k\le1$ and $u_x\le(1-k)g$. Then
$(x-g)(x+g-2u_x)\ge k(x^2-g^2)$. Consequently

$$
|v-u|^2-|w-u|^2 \ge
2(kb-|u_y|)|y|+(1-k)y^2+
2(u_z-(1-k)c)(c-z)+(1-k)(c-z)^2.
$$

Check nonnegativity on the **entire** ball. The infimum distance
is therefore the distance to $w$. The limiting placement need not
itself have positive clearance. Up to a zero-volume boundary, the
answer is the intersection with a ball centered at $w$ of radius
$p$. Use the two spherical caps on opposite sides of their radical
plane and bracket the square roots on the actual received inputs.
This construction is independent of DFND's source enclosures.

## Second control chosen after the single-lens replay

One full or absent parent made the first partial overlap identifiable
from the two individual volumes. Now put one ball of radius $1/64$ nm
at $(0,0,11/64)$ nm. The two individual lens volumes $L$ are equal
by reflection. Check both separately with the same independent proof.
Let $V$ be the pose volume.

* At 1.4 Å, each parent reaches its whole half of the pose.
  For positive x the squared distance to $w$ is at most
  $g^2+(c-q_z+t)^2 < p^2$. Reflect for negative x. The union has
  volume $V$, the shared volume is $2L-V$ and each exclusive share
  has volume $V-L$.
* At 1.6 Å, $g>p$ keeps the reached portions strictly separate.
  The union has volume $2L$, the shared volume is zero and the
  unreached volume is $V-2L$.

Require an honest enclosure before any spatial subdivision and the
same $10^{-8}$ fraction criterion after one bisection. The algorithm
must choose its cut without receiving the gate axis or pocket labels.

## What the calculation returns

The [BenchLab estimator](../../devtools/benchlab/pose_reach.py) accepts
the captured Topography, selected wet parent IDs, the exact received
reference and an aligned pose. Optional `section` limits the target
space. Source centers can lie outside that section. The model domain
must equal the captured center hull. The [fixed-window balance](fixed_space_pose_study.md#freeze-the-spatial-question)
keeps the original pose, atom IDs, unexpanded radii, frame and planes.
The estimator verifies the model, frame, graph, registered parents,
openings and single coverage of the mesh. It retains the result, mesh
and component keys. Selection changes the meaning of exclusivity.

For pose union $B$, atomic union $A$ and window $D$, assign
$W=|B\cap(D\setminus A)|$. For each point in this volume the covering
set consists of the selected parents whose [probe sweep](swept_volume.md#public-measurement)
contains that point. All volumes below are rational bounds in nm³.

| Read | Meaning |
| --- | --- |
| `by_feature[i]` | All of $W$ reached from parent $i$, including shared parts |
| `volume_for(i)` | Only $i$ reaches this part |
| `volume_for(i, j)` | Exactly these two parents reach this part, even in a larger selection |
| `volume_for()` | No selected parent reaches this part of $W$ |
| `reached`, `shared` | At least one, or at least two, counting each point once |
| `certified` | Guaranteed minimum volume for each exact covering set, with zero minima omitted |
| `unresolved_upper` | Single upper bound on the remainder after crediting all minima |

The remainder is uncertainty about assignment. Adding it to every
class simultaneously would overcount the pose. A missing key alone
cannot establish absence. `bounded` requires the remainder to fit
the requested fraction of **the whole pose**, using a positive lower
bound for $|B|$. `unresolved` retains the proven shares and marginal
intervals. A tighter request changes the acceptance test alone.

## How bounds are obtained

1. Partition $B$ on its own power cells. Intersect each cell with $D$
   and the atom's bounding box, then integrate inside its ball. This
   counts overlapping or duplicate pose atoms once. The sum and the
   outside portion must agree with the independent whole-pose interval.
   Every strict probe avoids $A$. Thus any clash inside $D$ belongs to
   the empty covering set before restricting to $W$. Subtract its upper
   bound once from that set's minimum, clipping at zero.
2. Reuse the [source enclosures](../../topomt/dfnd/core/body_sweep.py)
   from the strict DFND power cells. Test whether one trial center
   covers the target or all source hulls are separated from it.
   A dry target can still be reached. For an undecided cell, take the
   nearest retained trial to the pose atom center, with deterministic
   coordinate order for ties. Let $w$ denote its rounded location and
   $h$ the grid spacing in nm. A ball around $w$ of radius
   $\max(0,p-2h)$ is an inner bound up to zero volume.
3. For a target $y$ and any possible center $z$,
   $$|y-w|^2-|y-z|^2\le 2(y-w)\cdot(z-w).$$
   For pose atom center $q$, radius $t$, maximize
   $(q-w)\cdot(v-w)+t\|v-w\|_1$ over the remaining rounded source
   hull vertices $v$. Add $h(\|q-w\|_1+3t)$ for the rounding of the
   source vertices and cap the result below at zero. Call the bound
   $M$. Every reached target lies within $\sqrt{p^2+2M}$ of $w$.
   Round the square root up. Integrate both bounding balls against
   the pose inside the clipped cell. The larger of the two powers must
   be nonpositive. Split at their radical plane and use oriented
   triangle flux on either side. The gate cap formula is reserved
   for the independent test.
4. On a piece of volume $T$ with marginal hits $[l_i,u_i]$, the lower
   bound for exactly the nonempty set $K$ is
   $$\max(0,\sum_{i\in K}l_i-(|K|-1)T^+-\sum_{i\notin K}u_i).$$
   This follows by subtracting missed volume for members and hits
   for outsiders. A positive bound requires every member's lower
   bound to exceed every outsider's upper bound. Only prefixes sorted
   by descending lower bound need testing. The empty set receives
   $\max(0,T^--\sum_i u_i)$. The union covers at least the largest
   individual minimum. The sum of all upper bounds except the largest
   bounds the shared volume above, preserving proved zeros.
5. With multiple partial witnesses, bisect the current polyhedron's
   projected range along the most separated pair. Integrate both
   halves, check their sum against the parent volume and tighten the
   original bounds with the combined evidence. The default study uses
   one such cut per path and no extra source splits. Source and target
   depths are independently bounded. There is no guarantee that this
   direction resolves arbitrary competing shapes.

## From two balls to three pockets

**Follow-up specified before intersecting the poses, 26 December 2026.**
Keep the cap proof, exact rational inputs and $10^{-8}$ fraction test.

* Move the two positive end sites of `separated_gates` to $x=1$ nm,
  leaving the opposite end at its original coordinate. Recheck both
  anchor paths. At $z=11/64$ nm and $y=0$ put two balls of radius
  $t=1/128$ nm at $x=2t,3t$. The intersection of these equal balls is
  two caps of height $t/2$, or $5V/16$ for single-ball volume $V$.
  The total is $27V/16$. Check that the second ball is fully reached
  from the right and absent on the left at both radii. The left hit
  therefore equals its first-ball lens. The right hit adds $11V/16$
  to its first-ball lens. The left hit is fully shared.
* At 1.4 Å on this longer hull, shift the middle ball to
  $(3/512,0,21/128)$ nm, keeping $t=1/64$ nm. The whole-half proof
  still applies on either side of $x=0$. Check both partial lenses,
  their full union and the intersection by inclusion and exclusion.
  A cut through the shifted center can leave both claims partial in
  one piece. Require the individual intervals to remain usable even
  when the joint assignment misses the requested precision.
* The source inspection found three separate upper pockets on a
  triangular prism. Use $v=(5/16,0),(-5/32,\pm35/128)$ nm and
  $c=3/16$ nm. For each vertex put sites at $(v,\pm c)$, $(-v/4,0)$
  and $(v,0)$, with radii $1/64,17/256,21/256$ nm respectively.
  At $p=9/64$ nm each vertical rectangle between the prism axis
  and an edge midpoint $-v/2$ lies strictly inside its expanded
  midpoint obstacle. Check all four corners by convexity. These
  three barriers keep the three vertex sectors apart. Verify a
  strictly free probe at each $(3v/8,95/512)$ nm. Each must contain
  the whole pose at $(0,0,47/256)$ nm of radius $1/1024$ nm.
  The selected triple, shared and union volumes should all equal
  the single pose volume. Every proper covering set should be empty.
  Recheck after selecting just two of the three pockets.

## Results

The [independent controls](../../devtools/tests/test_pose_reach.py)
identify left and right by free anchor points inside the captured
pockets. Here left maps to `POC-2` and right to `POC-1`. The estimator
uses neither the anchors nor their signs. The table reports percentages
of the full pose, rounded after checking intervals. All three diagnostic
poses lie inside the empty hull.

| Pose | Probe (Å) | Left only | Right only | Both | Neither | Reached |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Four balls | 1.4 | 25 | 25 | 25 | 25 | 75 |
| Four balls | 1.6 | 25 | 25 | 0 | 50 | 50 |
| Offset ball | 1.4 | 0 | 93.16507 | 6.83493 | 0 | 100 |
| Offset ball | 1.6 | 0 | 77.40264 | 0 | 22.59736 | 77.40264 |
| Middle ball | 1.4 | 9.23412 | 9.23412 | 81.53176 | 0 | 100 |
| Middle ball | 1.6 | 2.89116 | 2.89116 | 0 | 94.21769 | 5.78231 |

For the middle ball, both parents individually reach 90.76588% at
1.4 Å and 2.89116% at 1.6 Å. Without a cut, these marginals already
pass the analytic checks. They leave up to 18.46824% and 5.78231%
respectively to assign. A single cut reduces the remainders below
$2\times10^{-11}$ of the pose. At 1.6 Å the shared **upper** bound
is zero. Every accepted share encloses its independent value within
the requested width. The offset test deliberately requests zero
remainder as well, which returns `unresolved` at both radii.

The 1 Å wall sphere in `two_chamber_tube` is fully reached at
2.15 Å on both meshes. This includes the [0.664184 Å³ inside dry cells](fixed_space_pose_study.md#tube-results)
on the buried mesh. The resident observable retains its own value.
The three-owner accounting test checks 792 distributions of five equal
volumes across all eight covering sets. It recovers the exact guaranteed
minima after grouping by identical marginal counts. This tests the
accounting rule. The prism below exercises the full geometric route.

### Asymmetric gates and the triangular prism

The overlapping pair has volume $27V/16$ as predicted. At 1.4 Å
the right pocket covers it completely and the left shares 4.05033%.
At 1.6 Å only the right pocket reaches any of it, covering 86.60897%.
The unclaimed 13.39103% is inside the hull and free of steric clash.
The remainders were below $2.1\times10^{-11}$ of the pose.

For the shifted ball, left and right reach 59.76189% and 98.84590%.
The two independent lenses and full-half proof imply **100% union**
and **58.60779% shared**. The depth limit counts successive cuts
along a path. The following intervals are rounded for display.

| Target depth | Union (%) | Shared (%) | Unassigned upper budget (%) | Decision |
| ---: | ---: | ---: | ---: | --- |
| 0 | 98.84590–100 | 58.60779–59.76189 | 2.30821 | unresolved |
| 1 | 99.04711–100 | 58.60779–59.56068 | 1.90579 | unresolved |
| 2 | 100 | 58.60779 | below 0.000000003 | bounded |

Both individual measurements pass the requested precision even at
depth zero. The common budget describes uncertainty in assignment.
Interpreting it as volume outside all sweeps would contradict the
independent proof. The tests require conservative bounds after one
cut and check the individual covering sets after two.

The prism input digest is
`c9f560bde8bc16db4aa3d56cfc799510eef5a56fb86a4f1c75895b176ca2a148`.
Three independent anchors identified `POC-1`, `POC-3` and `POC-4`.
Each reaches 100% of the small central ball. The volume assigned to
all three together, the shared volume and the union agree with one
ball. No proper subset owns a resolved exclusive share. Selecting
only the latter two assigns the full volume to that pair. The test
qualifies triple coverage from these separate pockets. It does not
exercise three simultaneously partial intersections.

### Four poses on the same source

`measure_pose_batch` checks the capture and integrates the empty reference
once. For each pocket it builds the candidate search over the combined
target boxes. Each pose retains its own power diagram, steric overlap,
individual hits, joint bounds and uncertainty budget. Target indices
are local to the batch so atom IDs may recur in different poses.
The [controls](../../devtools/tests/test_pose_reach.py) reverse the
batch and include an empty target, a clash, a restricted window and
an unresolved pose alongside bounded ones. All records agree exactly
with separate calls. A malformed pose fails the whole request.

On Ixtlilton in `MolI_dev@3.14`, one idle-priority CPU, one numerical
thread, the three pairs measured the following seconds after DFND
capture. Each pair compares separate calls with one batch.

| Order | CPU separate | CPU batch | Elapsed separate | Elapsed batch |
| --- | ---: | ---: | ---: | ---: |
| Separate first | 2.435 | 1.643 | 5.875 | 2.646 |
| Batch first | 2.409 | 1.642 | 4.053 | 2.779 |
| Separate first | 2.417 | 1.643 | 3.134 | 2.314 |

Median CPU time fell by 32% on these four small poses. Scheduling
on the shared host affected elapsed times. Peak RSS for the whole
process was 292,480 KiB. This does not isolate the batch's memory
cost. It keeps every clipped target until assignment. Use small
batches and measure peak memory separately before scaling.

```python
from fractions import Fraction as F
from time import perf_counter, process_time
from resource import getrusage, RUSAGE_SELF
from devtools.tests.test_pose_reach import _case, _four
from devtools.reference_validator.model import Atom, point
from devtools.benchlab.pose_reach import measure_pose_batch, measure_pose_reach
model, topo, left, right = _case(False, asymmetric=True)
keys = (left, right)
t = F(1,128)
pair = tuple(Atom(i, point(((i+2)*t, 0, F(11,64))),t) for i in range(2))
poses = (_four()[:1], _four()[1:2], _four(), pair)
def run(batch):
    start, cpu = perf_counter(), process_time()
    if batch:
        rows = measure_pose_batch(topo, keys, model, poses)
    else:
        rows = tuple(measure_pose_reach(topo, keys, model, p) for p in poses)
    print('batch' if batch else 'direct', round(perf_counter()-start,3),
          round(process_time()-cpu,3), getrusage(RUSAGE_SELF).ru_maxrss, flush=True)
    return rows
direct = run(False)
for batch in (True,True,False,False,True):
    assert run(batch) == direct
```

## Scope and decision

Keep this as a developer measurement under [#39](https://git.uibcdf.org/MolI/topomt/issues/39).
The [three partial owners](pose_reach_prism.md#measurements) have
controls with and without a clash and a [small batch memory check](pose_reach_prism.md#batch-memory-on-ixtlilton).
The original intermediate pose remains unresolved with directional
checks alone. The [joint calculation](pose_reach_mixed.md#results)
recovers its eight owner sets and their volumes in aligned chains of
five and seventeen spheres. On the shifted asymmetric gates, joint
integration at depth zero recovers the two-cap answer. A zero budget
still returns `unresolved` in the mixed prism control.
The [bent control](pose_reach_mixed.md#result-of-the-transfer) combines
partial reach, a clash and a half-window. The [delivery decision](pose_reach_mixed.md#delivery-decision)
retains the marginal and exclusive views for the package implementation.

The same pose can have fixed spatial occupancy and different probe
reach. These measurements give no ligand path, energetic preference,
affinity or evidence of biological binding. The work changes no G3
definitions, DFND labels, promotion rules or public methods.

## Reproduction and cost

Baseline `e2966776`, first protocol `0a7a6862`, implementation and
two-lens control `03265f8c`. In `MolI_dev@3.14` on Ixtlilton, use one
worker, a single CPU and one thread per numerical library. Run from
the checkout root.

```bash
python -m pytest --receptor=llm devtools/tests/test_pose_reach.py \
  devtools/tests/test_fixed_pose_space.py tests/test_swept_volume.py \
  tests/test_feature_pose.py \
  tests/test_scientific_attribution.py::test_real_provider_repeated_results_and_enclosing_workflow \
  tests/test_scientific_attribution.py::test_absent_backend_preserves_empty_science_and_host_bibliography \
  tests/test_scientific_attribution.py::test_recording_failure_does_not_replace_science_or_exception
```

All 55 tests passed in 87.36 s. Peak RSS was 311,980 KiB. The exercise
includes a real Ackredit capture, provider absence, renamed features
and altered frames. One separate timing pass measured wall time in
seconds for each call, including model checks and the fixed balance,
after DFND capture. Peak RSS for the pass was 296,484 KiB. These
observations characterize this Python reference on these inputs only.

| Probe (Å) | Four balls | Offset | Middle, no cut | Middle, one cut | Tube, original | Tube, buried |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1.4 | 0.665 | 0.806 | 2.463 | 4.615 | — | — |
| 1.6 | 0.670 | 0.848 | 2.462 | 4.816 | — | — |
| 2.15 | — | — | — | — | 0.364 | 2.248 |

```python
from fractions import Fraction as F
from time import perf_counter
from devtools.tests.test_pose_reach import _case, _four, _tube_model, _capture
from devtools.benchlab.pose_reach import measure_pose_reach
from devtools.reference_validator.model import Atom, point

def show(name, topo, ids, model, pose, depth=1):
    t = perf_counter()
    r = measure_pose_reach(topo, ids, model, pose, target_depth=depth)
    seconds = perf_counter() - t
    size = r.balance.pose_volume.lower
    shares = {key: round(float(100*v/size), 8) for key, v in r.certified.items()}
    print(name, ids, depth, r.status, round(seconds,3),
          float(r.unresolved_upper/size), shares, flush=True)

for large in (False, True):
    m, topo, left, right = _case(large)
    ids = (left, right)
    show('four', topo, ids, m, _four())
    offset = Atom(0, point((F(1,64), 0, F(11,64))), F(1,128))
    middle = Atom(0, point((0, 0, F(11,64))), F(1,64))
    show('offset', topo, ids, m, (offset,))
    for d in (0, 1):
        show('middle', topo, ids, m, (middle,), d)
for case in ('original', 'buried'):
    m, _ = _tube_model(case)
    topo = _capture(m)
    ids = tuple(k for k in topo if topo[k].feature_type == 'channel')
    wall = Atom(0, point([F(i,64) for i in (-19,17,1)]), F(0.1))
    show(case, topo, ids, m, (wall,))
```
