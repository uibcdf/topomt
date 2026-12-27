# Simultaneous reach and missed space inside a pose

26 December 2026 · [#39](https://git.uibcdf.org/MolI/topomt/issues/39)
· [Prism baseline](pose_reach_prism.md#measurements) at `8f7f473a`.

## Controls before measuring intersections

Retain the previous negative control, its original three anchor
matches and its precision requirement. Use the rational center hull,
SciPy/Qhull, the Python DFND backend and one worker. The probe has
radius $9/64$ nm. At $q=(0,0,43/512)$ nm a ball of radius $t=1/128$
nm has a neighborhood reached by all three pockets and one missed by
all three. In the original zero-cut calculation even the directional
test leaves the full distribution unresolved. Keep that option intact.

1. Recover all eight disjoint owner classes, the three marginal hits,
   union, shared volume and fixed pose balance at zero target cuts.
   Require agreement with the complementary calculation below and
   widths within $10^{-8}$ of the full pose. Require positive lower
   bounds for triple and empty sets. The other six signs remain open.
2. Repeat for five overlapping balls with radii $r=1/256$ nm and
   centers $q+(0,0,kd)$, $k=-2,-1,0,1,2$, $d=1/512$ nm.
   The same enclosing box and independent source proof apply.
   Each additional ball extends the union by a central slice of
   thickness $d$ through one sphere. Check the full volume against
   $4\pi r^3/3+4\pi(d r^2-d^3/12)$. Keep all overlaps single-counted.
3. Check projection onto two selected pockets, a clipped reporting
   window, reversed IDs, a deliberately unattainable precision request
   and the cases of coincident, nested and tangent witnesses. Preserve
   the previous result outside the supported intersection order.

### Larger control fixed after the first two poses

The five-ball chain occupies less volume than the original ball.
Inspection of the three independent witnesses suggested a longer
pose. Before measuring that pose, fix 17 spheres of radius $t$ at
$q+(0,0,ks)$ for $s=3t/2$ and $-8\le k\le 8$. The central sphere
repeats control 1. Predict complete triple reach on every additional
upper sphere and no reach by the selected pockets on every additional
lower sphere. Verify the former with free witnesses and the latter
with the excluded-source bound on the nearest lower sphere. All three
source sectors lie above the lower spheres, so translating farther
down only increases the distance. Check hull and clash separately.

Only consecutive spheres overlap. Each end should add exactly
$8\pi(st^2-s^3/12)$ to its respective class, with no change to the
other six absolute volumes. The total should be $125/8$ times the
initial volume. The joint budget remains $10^{-8}$ of the full pose.

## Complementary calculation

Use the [sector and obstacle proof](pose_reach_prism.md#independent-geometry)
to obtain three rational witnesses independently of DFND's source
clouds. Let $E(J)$ be the volume in the enclosing box outside all
balls in $J$. For pose balls $P$ and witness balls $J$, the pose
volume **missed** by all members of $J$ is

$$M(J)=E(J)-E(J\cup P).$$

Compute $E$ using minimum power cells from the reference validator's
plane triples. Subtract the classes with more misses to recover the
eight exact sets. Allow the volume of all three thin outer shells
from the witness proof as an error on any class. Check the single
ball marginals independently by the two-cap formula.

The estimator measures **intersections** with maximum
power cells on the clipped pose. The two calculations share the
validator's bounded face integral. The source construction, cell
enumeration and set accounting are different. Retain this limit
on independence when interpreting agreement.

## Direct bounds on joint reach

At `b656c5e1`, request `use_intersection_bounds=True` in the
[BenchLab single or batch calculation](../../devtools/benchlab/pose_reach.py).
The default keeps the previous result. A pose power diagram already
partitions the target union so each piece belongs to a single pose
ball. A piece is that ball intersected with its cell, the hull and any
window or refinement cuts. Work on one such piece at a time.

Let $S_i$ denote the part reached by pocket $i$, $B_i$ the inner ball
from [its source proof](pose_reach_study.md) restricted to the piece,
and $[l_i,h_i]$ the existing marginal bounds. The lower bound
comes from the inner ball, so $l_i\le |B_i|\le |S_i|\le h_i$.
For any group $J$ of partial owners, set $I_J=|\bigcap_{i\in J}S_i|$.
Measure the corresponding inner intersection $A_J$ with these bounds.

$$
A_J \le I_J \le
\min\left(\min_{i\in J} h_i,\ A_J+\sum_{i\in J}(h_i-l_i)\right).
$$

Any point added to the intersection belongs to at least one
$S_i\setminus B_i$. This gives a conservative error even when the
extra layers overlap. Singletons use their original marginal bounds
and $I_\varnothing$ is the whole piece volume, before subtracting clash.

To integrate $A_J$, include the pose ball with the inner witnesses.
Use power $P_i(y)=|y-c_i|^2-r_i^2$. A point lies in every ball
exactly when $\max_i P_i(y)\le 0$. For each potential maximum, the
differences $P_i-P_j$ are affine. The [integrator](../../devtools/benchlab/pose_intersections.py)
clips the piece's polyhedron by these half-spaces and integrates one
sphere in each resulting cell. Check the exact sum of cell volumes
against the uncut polyhedron. At coincident centers keep only the
smallest radius for that integral. Owner identities survive outside
the integral. Tangency alone contributes zero volume.

For the set $K$ of exactly those partial owners reaching a point, use

$$
V_K=\sum_{J\supseteq K}(-1)^{|J|-|K|} I_J .
$$

Add lower endpoints and subtract upper endpoints to certify a minimum.
Keep any owners covering the piece attached to each class and subtract
their possible missed volume. Intersect this proof with earlier
class minima by taking the larger lower bound per class. Apply the
existing clash subtraction to the empty class after summing the
pieces. The common remainder is the occupied upper bound less the
sum of all certified minima. It can be assigned only once.

**Work limit.** Two partial owners need one joint integral, three
need three pair integrals and one triple. At other counts the
original bounds still apply. A selected owner can cover the whole
piece or miss it outright, so this limit applies locally. When
`use_cap_bounds=True` too, a successful directional proof skips the
joint integrals. Requested spatial cuts can repeat the work. Keep
the requested settings with the result and inspect the remaining
budget before interpreting a missing class.

## Results

The three anchors map to A = `POC-1`, B = `POC-3` and C = `POC-4`
on the [original prism](pose_reach_study.md#asymmetric-gates-and-the-triangular-prism).
All entries are percentages of the whole pose rounded independently.
The first eight rows partition its volume. The last two summarize
the same classes. The three poses lie inside the hull with zero clash.

| Exact set of reaching pockets | One sphere | Five spheres | Seventeen spheres |
| --- | ---: | ---: | ---: |
| None | 18.68282 | 32.42319 | 47.99570 |
| A | 11.78255 | 7.32795 | 0.75408 |
| B | 8.70587 | 3.82046 | 0.55718 |
| C | 8.70587 | 3.82046 | 0.55718 |
| A and B | 11.20478 | 6.10160 | 0.71711 |
| A and C | 11.20478 | 6.10160 | 0.71711 |
| B and C | 8.14373 | 3.03664 | 0.52120 |
| A, B and C | 21.56960 | 37.36810 | 48.18045 |
| At least one | **81.31718** | **67.57681** | **52.00430** |
| At least two | **52.12289** | **52.60794** | **50.13586** |

In the single sphere the three individual shares are 55.76170%,
49.62399% and 49.62399%. Before the joint proof, the interval for
the triple ranged from zero to 49.62399%. Every class now has a
positive certified minimum. The long pose keeps the six singleton
and pair-only **absolute** volumes from the central sphere. Their
fractions decrease because the pose volume grows by a factor of 15.625.

The [comparison](../../devtools/tests/test_pose_mixed.py) requires
the measured intervals to contain the full reference intervals for
all eight classes, the marginals, union and shared volume. The five
overlapping spheres also pass in reverse order in a batch. For a
window $y\ge 0$, adding a class to its mirror with B and C exchanged
recovers the original class volume. When selecting B and C alone,
the shared class includes points previously reached by all three.
Requesting a zero remainder retains the measured lower bounds with
`unresolved` status. The [shifted asymmetric gates](../../devtools/tests/test_pose_reach.py)
now match their two-cap reference at zero cuts. The original
one-cut negative control still passes with the option off.

## Cost and reproduction

One observation per pose in a single `MolI_dev@3.14` process on
Ixtlilton. Use a single idle-priority CPU, one numerical thread,
3 GiB address space, no target cuts and the joint option alone.
Measure CPU after DFND capture, including source checks and fixed
balance. The counts refer to calls, including early exits. Peak
process RSS was 186,812 KiB. The remainder is a fraction of full
volume, distinct from the percentages above.

| Spheres | Pair calls | Triple calls | CPU s | Common remainder at most |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 3 | 1 | 8.089 | $1.90\times10^{-10}$ |
| 5 | 13 | 4 | 23.377 | $1.74\times10^{-10}$ |
| 17 | 3 | 1 | 8.947 | $1.22\times10^{-11}$ |

The compact chain needs more joint work than the longer chain.
Counting atoms alone would miss this difference. These observations
describe these three fixtures. A protein cost model needs separate
measurements.

```python
from collections import Counter
from resource import RUSAGE_SELF, getrusage
from time import process_time
from unittest.mock import patch
from devtools.tests.test_pose_mixed import SINGLE, CHAIN, LONG, _prism
from devtools.benchlab import pose_intersections as joint
from devtools.benchlab.pose_reach import measure_pose_reach

counts = Counter()
solve = joint._intersection

def count(cell, scale, balls):
    counts[len(balls) - 1] += 1
    return solve(cell, scale, balls)

model, topo, ids, _ = _prism()
with patch.object(joint, '_intersection', count):
    for pose in (SINGLE, CHAIN, LONG):
        counts.clear()
        start = process_time()
        r = measure_pose_reach(
            topo, ids, model, pose, target_depth=0, use_intersection_bounds=True,
        )
        seconds = process_time() - start
        v = r.balance.pose_volume.lower
        print(len(pose), counts, round(seconds, 3), getrusage(RUSAGE_SELF).ru_maxrss,
              r.status, float(r.unresolved_upper / v), flush=True)
        print({k: float(a / v) for k, a in sorted(r.certified.items())}, flush=True)
```

## Transfer controls fixed after the axial chains

Keep the same budget and the central sphere. On the
[prism with the extra obstacle](pose_reach_prism.md#protocol-before-intersection-measurements),
append a lower ball of radius $3t/4$ at $q-(0,0,3t/2)$ and an upper
ball of radius $5t/8$ at $q+(t/4,0,3t/2)$. Use the half-window $y\ge0$
inside the hull. Predict one lens lost to clash at the bottom, full
triple reach on the upper addition, and zero volume for the classes
containing the negative-y sector without its mirror up to the source
shell error. Test by reflection, the sector proof and analytic caps.

At the arithmetic boundary, use four point sources one radius away
from the center of a unit pose on the two horizontal coordinate axes.
With a unit probe each should reach 5/16 of the sphere. The opt-in
scheme must preserve the unresolved assignment and all marginals when
four witnesses are simultaneously partial on the same piece.

### Result of the transfer

At `a5de8069`, the [bent and four-source controls](../../devtools/tests/test_pose_mixed.py)
pass. Repeating the sector proof with the extra atom gives the same
three witnesses. By anchor the IDs are now `POC-1`, `POC-4` and
`POC-2` for A, B and C. Only the lower sphere meets the extra atom.
The two added spheres are disjoint and each overlaps the central
sphere in one lens. The two-cap formula accounts for each lens once.
The upper sphere lies inside all three witness balls, while every
selected pocket misses the lower sphere.

For the central sphere the witness at C reflects B across $y=0$.
Its distance on $y\ge0$ is at least the distance to B. In the inner
model, a class containing C alone or with just A therefore vanishes
in this half. The reflected class lies wholly in this half. A class
unchanged by reflection contributes half its original volume. Allow
the outer shell error again to transfer these statements to the
physical sweep. The two vanishing classes have lower bound zero
and upper bound below $2.79\times10^{-11}$ of the full pose each.

| Disjoint part of the bent pose | % of the full pose |
| --- | ---: |
| Outside the chosen window | 50.00000 |
| Clash inside the window | 5.51349 |
| Free and reached by at least one selected pocket | 32.06539 |
| Free and missed by all selected pockets | 12.42112 |

The in-window occupied volume is 44.48651% of the whole. The shared
part is 23.18590% of the whole, including 13.89307% reached by all
three. Both already contribute to the reached row. The common
uncertainty is at most $2.79\times10^{-11}$ of the whole. The
four-point control reproduces all four 5/16 marginals. At zero
cuts the joint proof retains the same empty set of certified
minima as the baseline. This last test exercises local arithmetic,
without asserting a four-pocket DFND geometry.

## Delivery decision

On 26 December the BenchLab evidence supported proceeding to a separate
optional pose reach query on selected strict wet parents under
[#39](https://git.uibcdf.org/MolI/topomt/issues/39). The [public
implementation](#public-reach-query) now meets the three checks below.
Keep the G3 resident occupancy definition and registered features unchanged.
Geometric reach alone supplies no ligand entry path, affinity or
preferred binding pocket.

1. Reuse the [pose and source record](../../topomt/topography/pose.py)
   for alignment, atom IDs, radii, units and frame. Validate the
   selected parent IDs and window against a single capture. Record
   the probe and the support separately from the pose.
2. Implement the runtime calculation in the package. Keep the
   complementary calculation and independent witnesses in the test
   suite. Compare the package with the original gate, prism and
   bent controls before exposing its output.
3. Show the four disjoint parts above first. Allow inspection of
   marginal hits, exact owner sets, shared mass and the one common
   remainder. Keep bounds, policy and status on saved readback.
   Test the optional calculation with real attribution, changed
   units, rejected source mismatches and an unavailable support.
   Avoid a silent interpretation of unresolved mass as unreached.

## Public reach query

**27 December 2026.** `Topography.evaluate_pose_reach` at `c3fecd88`
uses one strict shared-face DFND capture and an independently aligned
pose. Start with the [four-marker example](../../docs/content/user/reading_topography.md#which-pocket-reaches-each-part-of-a-pose)
and [measurement definition](../../docs/content/dfnd/measurements.md#probe-reach-on-an-aligned-pose).
The single positive radius belongs to the original detection. The
reference and pose radii used for clash and occupied space are unexpanded.
The pose does not enter the triangulation. A window clips targets while
retaining all sources. The two tube controls include reach into dry space.

### Dependence and checks

* `752bd0ff` puts the [assignment proofs](../../topomt/dfnd/core/pose_ownership.py)
  in the package. BenchLab and the public query share marginal, directional
  and joint reasoning and DFND source generation. Agreement between those
  two estimators alone is insufficient evidence.
* The [runtime geometry](../../topomt/dfnd/core/pose_geometry.py) clips
  a bounded cell per pose ball, partitions the intersecting receptor balls
  by minimum power and evaluates joint hits by maximum power. It checks
  the subcell volume sum and uses DFND's directed edge flux. The package
  needs neither the developer validator nor BenchLab. The [complementary
  reference](#complementary-calculation) uses analytic source bounds,
  vertex enumeration from plane triples, the validator's triangle flux
  and the sets of misses. Both integrators use a flux identity.
* The [public tests](../../tests/test_pose_reach.py) check each interval
  against its physical reference. For the reflected half-window, intersect
  the symmetric shell error with the nonnegative volume range. Two
  classes have zero lower bound there. Do not turn this into an exact
  absence claim. Additional controls cover repeated and mapped pose
  atoms, overlapping receptor sites, a disjoint window, source mismatch,
  a mouth in place of a parent, missing capture, participant IDs, pm
  display units, saved attribution and a renamed parent.

All percentages below use the whole pose. Shared space already contributes
to reached. The last column bounds the common remainder relative to the
whole pose, rounded up. The public calls used `source_depth=0` and a
budget of `1e-8`. All five met it.

| Synthetic pose | Outside % | Clash % | Reached % | Unreached % | Shared % | Remainder fraction at most |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Four markers at 1.4 Å | 0 | 0 | 75 | 25 | 25 | 2.46e-48 |
| Prism, single | 0 | 0 | 81.31718 | 18.68282 | 52.12289 | 1.90e-10 |
| Prism, five overlapping | 0 | 0 | 67.57681 | 32.42319 | 52.60794 | 1.74e-10 |
| Prism, seventeen overlapping | 0 | 0 | 52.00430 | 47.99570 | 50.13586 | 1.22e-11 |
| Bent, half-window | 50 | 5.51349 | 32.06539 | 12.42112 | 23.18590 | 2.79e-11 |

The [public report](../../topomt/dfnd/pose_reach.py) keeps every exact
membership class through three selected parents. More parents use sparse
output to avoid enumerating the power set. Missing keys share the same
remainder with all other classes. The joint calculation depends on the
number of **partial** owners of each piece. Four simultaneous partial
sources retain the four 5/16 marginals and an unresolved distribution
in the arithmetic control. No joint inference from four marginals was
admitted. The zero-budget prism keeps all eight certified minima.

Version 1 evaluates one pose with zero target cuts. Source refinement
is optional. BenchLab retains its batch and bisection experiments.
The measurements describe coverage by spherical probes in one frozen
reference frame. Transfer to proteins and prediction of fragment
occupation remain separate work.
