# When three pockets each reach part of the same pose

26 December 2026 · [#39](https://git.uibcdf.org/MolI/topomt/issues/39)
· Baseline `03161d52` · Follow-up to the
[prism and batch controls](pose_reach_study.md#asymmetric-gates-and-the-triangular-prism).

## Protocol before intersection measurements

Keep the prism, three upper anchors, 9/64 nm probe, SciPy/Qhull and
single-worker Python DFND. The earlier pose lay inside three probe
bodies. Here **all three pockets must intersect the same ball partially**.
The initial source inspection and a feasibility check of the reference
inequalities informed these choices. Freeze them before measuring reach.

Use a single ball of radius $t=1/128$ nm at $q=(0,0,z)$ in the
original center hull. For each selected pocket recover the feature ID
from its free anchor. The estimator receives neither those points nor
the expected covering sets.

| Control | $z$ (nm) | Prediction |
| --- | ---: | --- |
| Upper | 191/2048 | Every point has at least two owners. Each pair has a positive exclusive part and the three owners overlap. |
| Lower | 19/256 | The three reached portions are pairwise disjoint. A positive volume remains unreached. |
| Lower with clash | 19/256 | Add a reference atom at $(0,0,29/512)$ nm of radius $1/64$ nm. Keep all individual hits. Remove precisely the clash lens from the unreached part. |

The lower control with the extra site has source digest
`097fd0479bef8d0254decdeb322ba97bfacba31cb4031a28d2a7dd57bd8d8c5a`.
Its anchors can have different IDs. Compare corresponding sectors.
Require all marginal volumes, the eight exact owner sets, the union,
the shared volume and the fixed-space balance to enclose the independent
values within $10^{-8}$ of the full pose. Inspect the common uncertainty
before and after refinement. A broad valid bound is an unresolved result.

## Independent geometry

Retain the original proof that three radial rectangles block
communication between the three vertex sectors. Also close the entire
horizontal plane at $z=1/8$ nm inside the hull. Each half-sector in
this plane has projected vertices $0,M,V$ where $V$ is the outer
vertex and $M$ an adjacent edge midpoint. Cut the triangle at $V/2$
and $(V+M)/2$. The expanded obstacle below $M/2$ contains every corner
of the quadrilateral on the axis side. The expanded vertex obstacle
contains the remaining triangle. Check these inequalities exactly.
Thus each selected component stays above that plane in its own sector.

On the top face the two adjacent expanded midpoint obstacles intersect
in a pair of points. Approach the one facing $V$ from the free side by
moving along their perpendicular bisector, using a 120-bit upper bound
and one extra grid step. Verify the entire straight segment from this
rational witness $w_i$ to its anchor against every expanded sphere.

For any admissible center $v$ in this component and target $y$ in
the pose, certify $(y-w_i)\cdot(v-w_i)<\epsilon$ with
$\epsilon=2^{-90}$ nm². For each of the eight corners of the pose box
clip the upper sector to the opposite inequality. Split by the
bisector of the two midpoint obstacles. Enumerate the vertices of
each resulting convex polyhedron by rational plane triples. All its
vertices must lie strictly inside the nearer expanded sphere, proving
the exclusion by convexity. Linearity then extends the bound to
the entire box. The calculation uses no DFND source enclosures.

On the target, the actual sweep lies between concentric balls about
$w_i$ of radii $p$ and $\sqrt{p^2+2\epsilon}$. Integrate their lenses
by the two-cap formula. For a pair of witnesses with midpoint $m$,

$$
\frac{|y-w_i|^2+|y-w_j|^2}{2}
= |y-m|^2+\frac{|w_i-w_j|^2}{4}.
$$

In the upper control the maximum is below $p^2$ for each pair.
Two owners cannot both miss a point. For pose volume $V$ and
individual hits $L_i$, the volume reached by exactly the other two
is $V-L_i$. The triple is $\sum_i L_i-2V$. In the lower controls
the minimum exceeds $p^2+2\epsilon$ for each pair. Only the three
singletons contribute to the union. Check that the extra atom
intersects the pose inside the hull, independently integrate its cap
pair and count that overlap once.

## Memory protocol

Use fresh Linux processes with one numerical thread and a common
captured asymmetric gate control. Repeat the four poses of the
[earlier batch](pose_reach_study.md#four-poses-on-the-same-source)
in small batches. Separate the working set after capture from the peak
while evaluating and retaining all results. Compare batch and separate
calls, including an exact check of the returned records. Keep repeated
poses distinct. Start with one, four and eight poses and increase only
if the measurements and host pressure permit.

## A second proof using directions

The [estimator](../../devtools/benchlab/pose_reach.py) can now opt in
with `use_cap_bounds=True`. The default preserves the previous study.
For each partially covering owner the existing source calculation bounds
its sweep on this piece between two balls of radii $l_i,h_i$ with the same
trial center $w_i$. Use the **outer** radius for hits and the **inner**
one for misses. The following test uses neither the prism planes nor
the midpoint argument of the [independent reference](../../devtools/tests/test_pose_prism.py).

Write $v_i=w_i-q$, $d_i^2=v_i\cdot v_i$ and $y=q+su$ with $|u|=1$
and $0<s\le t$. The center itself has zero volume.

| Event | Necessary projection | Requirement |
| --- | --- | --- |
| Hit | $v_i\cdot u\ge(d_i^2-h_i^2+s^2)/(2s)$ | $d_i^2-h_i^2\ge t^2$ |
| Miss | $-v_i\cdot u\ge(l_i^2-d_i^2-s^2)/(2s)$ | $l_i^2-d_i^2\ge t^2$ |

Under the stated requirements the projection bound decreases with $s$
and stays nonnegative. Denote its value at $t$ by $a_i$. If two events
of the same kind occur in the same direction, decomposing both vectors
along $u$ and perpendicular to it gives

$$
v_i\cdot v_j\ge a_i a_j -
\sqrt{(d_i^2-a_i^2)(d_j^2-a_j^2)}.
$$

Exclude the pair only after checking the sign and a strict squared
inequality with rational arithmetic. Require all possible owners to
participate and every pair to separate. Otherwise retain earlier bounds.
Disjoint hits give singleton volumes. Disjoint misses assign each missed
part to exactly the other owners. The marginal bounds already give the
lower bound on the all-owner part. This proof also applies to the
clipped pieces of a pose power diagram. Requested cuts still run and
intersect their bounds with these. A clash can only belong to the
unreached class before restriction to occupied space.

## Measurements

On `f17e300b` with no cuts, all three cases satisfy the frozen
$10^{-8}$ tolerance. Entries are percentages of the **whole** pose,
rounded independently. Shared counts each point with two or more
owners once. The triple is included in shared.

| Pose | Reached | Shared | Triple | Unreached and free | Clash |
| --- | ---: | ---: | ---: | ---: | ---: |
| Upper | 100 | 100 | 97.044871 | 0 | 0 |
| Lower | 2.142041 | 0 | 0 | 97.857959 | 0 |
| Lower with clash | 2.142041 | 0 | 0 | 73.541553 | 24.316406 |

In sector order the upper pair-only parts, indexed by the missing
owner, are 0.189940%, 1.382595% and 1.382595%. The two lower poses
have the same three single-owner contributions of 1.471998%, 0.335021%
and 0.335021%. The extra atom changes the feature IDs. The three anchor
matches change from `POC-1, POC-3, POC-4` to `POC-1, POC-4, POC-2`.

The common unresolved upper budget below is a **fraction** of the
whole pose. Earlier bounds contained the reference but exceeded the
tolerance. Times in the last column are individual CPU observations
of the opt-in estimator after capture.

| Pose | Original, no cuts | Original, one cut | Directional, no cuts | CPU s |
| --- | ---: | ---: | ---: | ---: |
| Upper | 0.02955129 | 0.00379879 | 4.48 × 10⁻¹² or less | 4.262 |
| Lower | 0.01340085 | 0.01340085 | 3.60 × 10⁻¹² or less | 4.445 |
| Lower with clash | 0.01340085 | 0.01340085 | 2.46 × 10⁻¹² or less | 8.749 |

**Scope of the directional proof.** Keep this option in BenchLab. A follow-up at
$z=43/512$ nm has both a triple-covered neighborhood and an unreached
neighborhood. Strict inequalities at opposite poles prove both.
Neither disjointness test applies. The zero-cut calculation leaves
the entire class budget unresolved even though it bounds individual
hits and the union. The [joint intersection study](pose_reach_mixed.md#results)
retains this negative control and resolves all eight classes with
the additional option, including two longer poses.

## Batch memory on Ixtlilton

Use `MolI_dev@3.14`, SciPy/Qhull and Python DFND. Run the script
below on one idle-priority CPU with one numerical thread per library,
3 GiB address limit and the directional check on with one target cut.
Each row uses a fresh process. A sleeping observer shares its CPU,
sampling Linux `smaps_rollup` about every 50 ms and once at completion.
The CPU cost includes this observer. The separate process high-water
counter includes startup. The equality replay starts after recording
both measurements. All six comparisons were equal, including repeated
poses in order.

| Poses | Calls | After capture KiB | Highest sampled KiB | Increase KiB | Process peak KiB | CPU s |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | Separate | 291504 | 291636 | 132 | 291632 | 0.393 |
| 1 | Batch | 291636 | 291772 | 136 | 291816 | 0.410 |
| 4 | Separate | 291520 | 292200 | 680 | 292196 | 2.683 |
| 4 | Batch | 291512 | 292216 | 704 | 292192 | 1.800 |
| 8 | Separate | 291624 | 292472 | 848 | 292380 | 5.279 |
| 8 | Batch | 291536 | 292376 | 840 | 292356 | 2.750 |

The Linux counters use different accounting and can disagree by a
few pages. Sampling can miss short peaks. With one run per cell and
similar increases at eight poses, no memory advantage is established.
The batch retains all clipped targets. Do not extrapolate to larger
ligands, more owners or protein captures.

```bash
set -e
for n in 1 4 8; do
  for mode in separate batch; do
    python -B - "$n" "$mode" <<'PY'
from fractions import Fraction as F
from gc import collect
from resource import getrusage, RUSAGE_SELF
from sys import argv
from threading import Event, Thread
from time import process_time
from devtools.benchlab.pose_reach import measure_pose_batch, measure_pose_reach
from devtools.reference_validator.model import Atom, point
from devtools.tests.test_pose_reach import _case, _four

def rss():
    with open('/proc/self/smaps_rollup') as stream:
        return next(int(line.split()[1]) for line in stream if line.startswith('Rss:'))

def observe():
    while not done.wait(0.05):
        samples.append(rss())

model, topo, left, right = _case(False, asymmetric=True)
inputs = topo, (left, right), model
t = F(1, 128)
pair = tuple(Atom(i, point(((2+i)*t, 0, F(11,64))), t) for i in range(2))
panel = (_four()[:1], _four()[1:2], _four(), pair)
poses = tuple(panel[i%4] for i in range(int(argv[1])))
def run(mode):
    if mode == 'batch':
        return measure_pose_batch(*inputs, poses, use_cap_bounds=True)
    return tuple(measure_pose_reach(*inputs, pose, use_cap_bounds=True) for pose in poses)

done = Event()
samples = []
monitor = Thread(target=observe)
collect()
monitor.start()
baseline = rss()
cpu = process_time()
try:
    rows = run(argv[2])
finally:
    cost = process_time() - cpu
    samples.append(rss())
    done.set()
    monitor.join()
high = getrusage(RUSAGE_SELF).ru_maxrss
assert rows == run('separate' if argv[2] == 'batch' else 'batch')
print(len(rows), argv[2], baseline, max(samples), max(samples)-baseline,
      high, round(cost,3), len(samples), flush=True)
PY
  done
done
```
