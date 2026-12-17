# Thermodynamics and kinetics of a probe on the DFN

Two chambers of equal volume can accommodate a neutral hard probe equally
well even if it takes a long time to pass through the throat between them.
Likewise, two points on the same exposed wall can both have a route into a
pocket and give very different chances of reaching it before escape.
This study asks what geometry alone can tell us about these observations.

**Development plan, updated 2026-12-14.** The two-mouth and Y studies
give graph observations. The shell and staggered chamber supply bounded
volumes. The five [acceptance decisions](#how-to-carry-the-study-into-benchlab)
remain open. The [feature and motif plan](feature_and_motif_development_plan.md)
provides anchors, volumes and routes.

## Spatial inputs from the DFN

Use the [spatial itinerary](spatial_characterization_itinerary.md) to
compare the following quantities on the same physical selection. Preserve
the original node and patch records alongside each spatial projection.

| Study | What to take from the geometry | Check before interpretation |
| --- | --- | --- |
| Equilibrium (#182) | The two sides of the [paired throat](spatial_characterization_itinerary.md#1-divide-a-wet-region), including partial node volumes | Normalize on a declared finite domain at each radius. Compare side weights and their log ratio across meshes. Verify exposed atomic wall areas separately. |
| First passage (#183) | Physical terminal sets, passage areas and disjoint bins along a route | Compare equal-crossing, area-weighted and directed walks on their own terms. A region straddling a target needs a resolved transition model or an unresolved first hit. |
| Funnel (#184) | Connected near-wall support with an assigned wall, core and exits | Preserve detachment and exterior escape separately. A short Euclidean gap across a blocked wall supplies no passage. |
| Clock (#185) | Resolved volumes, physical path lengths and cross-sections | Test conductances, waiting laws and sensitivity to the entry patch against independent transit times before using seconds. |
| Maximum caliber (#186) | Matched regions and observables under a declared prior | Keep fitting and prediction sets separate. Preserve transitions of zero prior probability and report incompatible constraints. |

For a spatial bin $B$ and disjoint regions $D_i$, equilibrium mass is
proportional to $\sum_i V(D_i\cap B)$ under the uniform hard-probe model.
For unequal path bins report the bin widths and distinguish mass per bin
from density per unit length. Include all admissible partitions when a
boundary is ambiguous. Compute each ratio within one complete partition
before reporting its range.

In the [paired tube](../../docs/content/benchlab/synthetic/two_chamber_tube/throat_volumes.md)
the same plane follows faces or divides a wet node, depending on
the mesh. Including the two partial volumes recovers the same side
weights on both meshes. Across the narrow closure bracket the left
fraction changes from 0.060200657 to 0.060200565. The latter refers
to an ensemble prepared in both rooms. A probe starting on the
right has zero probability of reaching the left inside the hull
after closure. [Intervals and free energy](../pending_proposals/dfnd_probe_configurational_weights.md#two-sides-of-the-same-throat-2026-12-14)

A walk on the original DFN observes a **node**. Assigning its visits
to subvolumes in proportion to their sizes would assume uniform mixing
within that node. Even with that assumption, occupation fractions do
not determine which side was hit first. Test a refined graph and its
crossing law or retain the original resolution. Keep the resulting
visit profiles separate from equilibrium free energies.

## Set up the experiment

Fix the frame, all atomic centers and radii, the probe radius $r$ and the finite
convex hull $H$ of the atomic centers. A center is free where its all-atom
clearance $c(x)$ exceeds $r$. A strict DFN node represents a connected part of
this space inside one tetrahedron. A jump crosses a connected free patch into
its incident region. Keep parallel patches distinct, along with the owning
component and the mouth of each exit. [Geometry and probe](../../docs/content/dfnd/geometry_and_probe.md) · [Exterior and boundaries](../../docs/content/dfnd/exterior_and_boundaries.md)

| Experiment | Preparation and stopping rule | Question it answers |
| --- | --- | --- |
| Finite configurational equilibrium | Sample allowed center positions uniformly in a specified finite support. Include sealed regions when the preparation calls for them. | How is the equilibrium population divided among nodes and chambers? |
| Ocean excursion | Start just inside a named mouth, with a declared distribution over its entry patches. Stop on the first crossing back to the ocean, retaining the exit mouth. | Where does the probe go after admission, how long does it stay and where does it exit? |
| Interior passage | Seed a stated distribution in a chamber core. Mark the destination core, returns and any competing exterior exit. | How often does the probe reach the other core, and how long do successful transitions take? |
| Surface approach inside the hull | Seed patches of an exposed region of one wet component. Track the route into a named pocket core, with separate outcomes for leaving a near-wall layer and returning to the ocean. | Which parts of a funnel can feed its interior while the probe stays close to the wall? |

An excursion explores a single finite component. A common reservoir may send
a fraction $a_c$ of entries to component $c$. If the mean time per excursion
there is $\bar t_c$, its share of time spent inside the hull is
$a_c\bar t_c/\sum_d a_d\bar t_d$. A sealed component has zero entry weight
from that reservoir and can still be studied from an interior seed. Comparing
components this way requires an entry law. An absolute rate from bulk would
also require an incoming flux or an exterior clock. The spatial calculations
in this plan stay inside the hull.

## Thermodynamics of nodes and chambers

At fixed temperature the ideal hard probe has the same potential energy at
every allowed center position. A region $i$ with allowed volume $V_i$ has
equilibrium probability $\pi_i=V_i/\sum_j V_j$ on the chosen support. Hence

$$
F_i-F_j=-k_BT\ln(V_i/V_j), \qquad S_i-S_j=k_B\ln(V_i/V_j).
$$

The difference is entropic. Report dimensionless volume ratios and free-energy
differences in $k_BT$, giving $T$ if converting to energy units. For a chamber
$A$, sum the volumes of its disjoint regions before taking the logarithm.
Subdividing one DFN node then preserves the chamber's weight. Comparing
separately normalized components requires their volumes and a common reference.
Record a certified zero, a positive volume inaccessible from the chosen source,
and an unresolved volume as distinct outcomes.

**Where the node weights come from.** A tetrahedron can contain two disjoint
free regions. The [current volume measurement](../../topomt/dfnd/data.py)
rejects a resident carrier shared by different wet components. Even a bound
for one entire component leaves its individual node weights unknown. Measure
each disjoint local volume on its spatial support. Check coverage and
conservation against an independent volume interval at the same probe and
repeat after subdividing a region without changing the chamber. The six-atom
[split carrier](../../docs/content/benchlab/synthetic/separated_gates/index.md)
tests ownership. Its topology certificate supplies no numerical node weights.

If $0<L_i\le V_i\le U_i$ and $0<L_j\le V_j\le U_j$, the bounds for
$(F_i-F_j)/(k_BT)$ run from $-\ln(U_i/L_j)$ to $-\ln(L_i/U_j)$.
A lower volume bound of zero permits an unbounded endpoint. Record the
bound and whether zero volume was proved before reporting a logarithm.

**A worked depth profile.** For the Y at 2.4 Å we now have disjoint
positive volumes for all 85 original regions and a separate integral of
the complete hull. Summing the volumes at a fixed hop distance before
taking the logarithm defines a configurational profile on that coordinate.
At nearest-mouth depth eight the result is −3.542 $k_BT$ relative to
depth zero. Applying the same projection to visits from matched injection
gives a dimensionless log ratio of −0.336. The study retains all four
coordinates, the entry laws and the comparison with the 71 depth groups.
The coordinate can pool disconnected arms. A bottleneck interpretation
needs an explicit transition and a check against spatial resolution.
[BenchLab profiles](../../docs/content/benchlab/synthetic/branched_tube_y/profiles.ipynb) · [Configurational-weight record](../pending_proposals/dfnd_probe_configurational_weights.md#configurational-weights-on-the-three-arm-tube)

On the same Y, the uphill experiment assigns each region an exact probability
of escape or of reaching a particular closed level group. Downhill paths
identify the viable routes in reverse. Removing the traps before drawing
walks changes the exit split even among successful paths. Specify the
direction, terminal law and ensemble when interpreting visit frequencies
or an occupation profile. [Per-region trap experiment](../pending_proposals/dfnd_patch_first_passage.md#fugitive-walks-and-the-cost-of-escaping-a-trap)

**A worked radius change.** In `shell_with_opening` the verified models for
1.4 and 3.0 Å differ only in probe radius. In their common finite hull, allowed
volume falls from approximately 0.119933998 to 0.00982842986 nm³. The one
region changes from open to sealed. Dividing the lower final bound by the
upper initial bound, and the upper final by the lower initial, gives a fraction
of **0.08194866** to the digits shown. Thus $\Delta F/(k_BT)=+2.501662$ and
$\Delta S/k_B=-2.501662$ for the configurational change. At 3.0 Å the entrance
probability from the ocean is zero even though this finite configurational
weight remains. At 5 Å the validator finds no free center in the hull.
[1.4 Å volume bounds](../evidence/reference_validator_edge_volume_v1/original_retry/shell_with_opening/profile_0/verification.json) · [3.0 Å volume bounds](../evidence/reference_validator_edge_volume_v1/original_retry/shell_with_opening/profile_1/verification.json) · [BenchLab reference](../../docs/content/benchlab/synthetic/reference_validator_report.md)

This example also gives a work protocol for Jarzynski's equality
$\langle e^{-\beta W}\rangle=e^{-\beta\Delta F}$, with $\beta=1/(k_BT)$.
Prepare the probe uniformly over all allowed positions at the smaller radius
and increase its radius instantaneously, keeping the hull and atoms fixed.
In the hard-exclusion limit $e^{-\beta W}$ is one at positions still allowed
and zero at newly excluded positions. Its average is the volume ratio above.
Separate walks at fixed radii supply first-passage statistics. Applying the
work identity requires the equilibrium preparation and a defined change of
the interaction. [Jarzynski](https://doi.org/10.1103/PhysRevLett.78.2690)

### Wall area from the change in habitable volume

**Partial controls, 17 December 2026.** [Curved walls by source atom](opening_shape.md)
now use a flux integral on whole components. The disjoint sector, mixed
area fraction, sector volume change and cube cap controls pass. The
[public reader](feature_wall_areas.md#additional-moving-wall-protocol)
now passes the disjoint and overlapping tetrahedron checks, including
the three clipped caps per atom at 1.00 Å. The [angular control](center_volume_balance.md#wall-integral-through-enclosure)
also covers loss of exterior access and disappearance of fit. Chemical
annotation coverage and more general connected supports remain open.
The static measurements do not assign rates or binding energies.

Which atoms form the wall experienced by the probe center? Fix the atomic
model, the hull and a spatial support $S$ such as the entire hull. Let
$V_{\rm fit}(r)$ be the habitable center volume in $S$, including enclosed
space. On each atom's sphere of radius $R_i+r$, measure the area $A_i(r)$
inside $S$ that faces free space. Portions covered by another expanded ball
are buried. The fixed artificial boundary of $S$ contributes no moving
wall. At regular radii, increasing $r$ moves each exposed piece outwards
at unit speed. Consequently

$$
-\frac{dV_{\rm fit}}{dr}=\sum_i A_i(r),\qquad
V_{\rm fit}(r_1)-V_{\rm fit}(r_2)=\int_{r_1}^{r_2}\sum_i A_i(r)\,dr .
$$

Use the finite-interval identity to compare independently measured volumes
(Å³) and spherical areas (Å²) with their errors. A component can lose an
entire connection to the ocean at a single radius, so this identity uses
total habitable volume on the fixed support. To label a chamber wall at a
given probe, identify the incident free region on each patch. Split patches
where ownership changes and retain ambiguous coincident-atom assignments
while counting their union once. For the configurational free energy at fixed
temperature on the same finite support, this gives
$d(F_{\rm conf}/k_BT)/dr=\sum_i A_i/V_{\rm fit}$ where the volume is positive
and differentiable. [Volume and surface area of parallel sets](https://arxiv.org/abs/0905.3279)

**Analytic control.** Use the [ideal tetrahedron](../../docs/content/benchlab/synthetic/regular_tetrahedron/artifacts/regular_tetrahedron_v1/input.json)
with edge 5.3 Å and atomic radius 1.70 Å. At probe 0.80 Å the four expanded
balls are disjoint. Each sphere contributes the solid angle
$\Omega=3\arccos(1/3)-\pi$ times $(1.70+0.80)^2$. Recover four equal areas
and **13.78214 Å²** in total. Between 0.70 and 0.90 Å the sectors remain
disjoint. Their exact occupied volumes are $\Omega(R_i+r)^3/3$ apiece.
Use their difference across this interval to check the area integral.
[Existing sector-volume control](../../tests/test_volume_reference.py)

**Chemical weighting.** Keep source atom, wall patch, incident region and
probe with each area. For a declared partition into polar, apolar and
unassigned patches, divide each area by the chamber's total wall area and
report annotation coverage. A zero denominator gives an undefined fraction. As
a mapping control, freeze a derived tetrahedron with one radius of 1.30 Å
and three of 1.70 Å. At probe 0.80 Å a synthetic label on the smaller
atom gets $2.10^2/(2.10^2+3\times2.50^2)$ of the area, about 19.0%.
Changing only the labels must preserve the geometry. To test partial burial,
return to four equal radii at probe 1.00 Å. Adjacent expanded balls now
overlap. Compare each wall area with an independent calculation of the
three buried spherical caps clipped to its vertex sector. Regional polarity
uses qualified molecular annotations and the exposed patches of the particular
feature. [Regional physicochemistry study](../pending_proposals/topographic_physicochemistry.md)

### What an ensemble of visits measures

For a specified source, distinguish the probability of *ever reaching* a node,
its expected visit count per excursion, its fraction of *all jumps* and its
fraction of *all elapsed interior time*. Pool the visits or time across
excursions before normalizing. The dimensionless profile $-\ln(p_i/p_j)$ for
jump fractions describes that source and jump rule. For symmetric patch
weights, feeding every boundary patch in proportion to its outgoing weight
makes pooled jump occupation proportional to total incident weight at each
node. Stopping each path at the ocean is compatible with this reversible
reservoir. In the two-mouth example, 21.18% of these excursions reach the
origin region and 9.57% of interior visits occur there. [Matched-reservoir calculation](../evidence/dfnd_absorbing_walk_v1/README.md#which-node-occupancy-has-a-thermodynamic-interpretation)

A genuine nonequilibrium free-energy question can also be posed. Prepare a
physical population on the same finite support and measure its distribution
$p$ at a specified time. For regions internally at equilibrium, its excess
free energy is $k_BT\sum_i p_i\ln(p_i/\pi_i)$. With unresolved internal
distributions this expression is a lower bound. It compares physical state
populations at the same Hamiltonian. A histogram accumulated over the jumps
of terminated paths has a different sampling law. [Nonequilibrium free energy and relative entropy](https://doi.org/10.1209/0295-5075/95/40004)

## Kinetics from a node to a basin

On the [three-arm Y](../../docs/content/benchlab/synthetic/branched_tube_y/first_exit.ipynb),
the splitting probabilities from each distal landmark favor its own mouth.
The most balanced choice is near the reference origin in the saved fine
and grouped walks. An unequal-arm tree moves that maximum away from its
junction. This experiment also measures how much equal-depth aggregation
changes each exit probability. [Measurements and remaining physical criteria](../pending_proposals/dfnd_patch_first_passage.md#first-exit-fields-on-the-y-and-bend)

The public channel profile uses these original-region fields. At the Y
origin the probability of an eastern exit drops by 8.05 percentage points
when six graph steps are added at the eastern mouth. Aggregating the
original accessible volumes by pairwise detour gives a separate
configurational free-energy profile with an explicitly identified
reference layer. The added terminal states carry no assigned physical volume.
[Y and bend terminal-length experiment](../../docs/content/benchlab/synthetic/branched_tube_y/graph_arms.ipynb)

**Construct the transitions from physical crossings.** The [strict graph
builder](../../topomt/dfnd/region_graph.py) records ordinary two-sided face
patches. Where opposite triangulations share a plane, it records each connected
free piece of their overlap as a *seam* with two incident regions. Count the
common piece once. Retain distinct passages between the same regions until
their weights have been assigned, then sum them for a transition probability.
Only a hull patch leads to the ocean. The [neighbor query](../../topomt/dfnd/data.py)
returns distinct region IDs and loses the multiplicity needed here.

For the equal-patch model declare the partition used for one jump. For the
area model integrate the free part of each crossing with an error bound.
Check that subdividing a planar passage preserves its total free area and
conductance to the same destination under that model. Exercise the existing
[opposite-diagonal control](../../tests/test_dfnd_shared_faces.py), two
parallel passages, and the ideal regular tetrahedron. Its four equiprobable
exits have about 0.141396 Å² of free area apiece at 1.20 Å and 0.00051679 Å²
at 1.35 Å. A whole triangle's area would miss this change. Keep unresolved
weights and their effect on the probabilities explicit. [Aperture calculation](../evidence/dfnd_absorbing_walk_v1/README.md#two-controls-for-interpreting-the-result)

The [paired section walks](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/fixed_sections.md)
demonstrate why the destination matters. Subdividing the same terminal
passage preserves its summed area for each source. Changing the internal
regions can still change the first-hit probabilities. The
[stepwise check](../pending_proposals/dfnd_patch_first_passage.md#first-crossing-and-eventual-target)
also measures returns that end on the other side of the first section.

The pilot compares equal weight per connected patch with weight proportional
to its area free to the probe center. From the origin of `two_openings_pinhole`
at 1.0 Å, the probability of using the small exit is 30.74% with equal weights
and 3.35% with area weights. For entry through a mouth, choosing its patch by
area and retaining that rule for subsequent jumps gives a different experiment.

| Entry | Exit through the opposite mouth | Median / mean steps to either exit | Mean steps given a crossing |
| --- | ---: | ---: | ---: |
| Large mouth | 0.71% | 3 / 57.56 | 266.41 |
| Small mouth | 42.70% | 4 / 119.06 | 266.41 |

Reversal pairs successful paths under these symmetric weights and matched
entry rules. Their conditional durations have the same distribution in either
direction. With both entrances fed according to area, each crossing direction
accounts for 0.696% of all excursions. [Frozen patch weights, equations and replay](../evidence/dfnd_absorbing_walk_v1/README.md#excursions-from-the-ocean)

| Scale | Observable and its interpretation |
| --- | --- |
| Microstate | In a continuous-time Markov model, $k_{ij}$ is a rate to one destination. The total exit rate is $\lambda_i=\sum_{j\ne i}k_{ij}$, with mean holding time $1/\lambda_i$. A jump probability alone supplies no clock. |
| Basin | Starting from a specified distribution in $A$, record survival $S_A(t)=\Pr(T_{A^c}>t)$ and each exit destination. The escape rate among survivors is $-d\ln S_A/dt$. An exponential survival law justifies a constant total rate for that preparation. |
| Core to core | First arrival at $B$ includes waiting and failed attempts. The flight on a successful path runs from the last departure from $A$ to the first arrival at $B$. Report the chance of success alongside the conditional time, with returns to $A$ and escapes to the ocean counted explicitly per attempt. |
| Connecting passage | From an intermediate region measure the probability of hitting $B$ before $A$ or the ocean, and count the oriented patch crossings on successful paths. A throat may carry a large share of reactive flux with little residence. Map the patches back to the wall and test alternative routes by cutting a complete section. |

The large-mouth preparation loses 48.50% of walkers on the first step. A
constant escape probability with the same mean lifetime predicts 1.74%.
For a check on waiting versus flight, use the analytic example with two
single-node chambers of volume $V$ and a connecting neck of volume $v$.
With conductance $g$ on each of the two links, the means for leaving the
first chamber, first reaching the second, and flying there on a successful
attempt are $V/g$, $(2V+v)/g$ and $v/(2g)$. In the BenchLab dumbbell the two
enclosed chamber anchors communicate at 1.4 Å and separate at 2.2 Å. A
conditional flight time is undefined once the success probability is zero.
[Three-state derivation](../evidence/dfnd_absorbing_walk_v1/README.md#exit-from-a-node-exit-from-a-basin-and-flight-between-basins) · [Dumbbell](../../docs/content/benchlab/synthetic/dumbbell/index.md) · [Transition path theory](https://doi.org/10.1137/070699500)

Before solving first-passage equations, classify the closed communicating
classes and identify the success and competing outcomes reachable from the
preparation. Retain any probability of never reaching a stopping outcome.
Solve for the transient states with those boundary conditions. If the
probability of never hitting the target is positive, its unconditional mean
first-hitting time is infinite. The mean conditional on success is defined
only when success has positive probability. Test a sealed component, a
competing ocean exit and an unreachable core. A run with no observed arrivals
provides a sampling bound when the sampling law and sample size are known.

For a candidate physical clock, use symmetric conductances $g_{ij}$ in volume
per time and rates $k_{ij}=g_{ij}/V_i$. Detailed balance then gives time
occupations proportional to $V_i$. Multiplying every conductance by the same
factor inversely scales all times while preserving both populations and
splitting probabilities. Specify diffusivity, including its treatment across
probe radii. Test dependence on the entry patch into a node, waiting-time
distributions and robustness to spatial refinement. Seconds need an independent
diffusion reference with the same preparation and boundary conditions.
[Brownian escape through a small opening](https://arxiv.org/abs/math-ph/0412048)

Start the clock test with an interval of length $L$, constant diffusivity $D$,
reflection at zero and absorption at $L$. For a center starting at $x$,
$D\,t''=-1$, $t'(0)=0$ and $t(L)=0$ give
$t(x)=(L^2-x^2)/(2D)$. Check convergence on successive spatial refinements
and the inverse scaling with $D$. Then fix all fitted parameters and predict
a different geometry or preparation with independently established times and
error bounds. Record the expected uncertainty before fitting.

## Surface approach to a pocket inside the hull

The initial application is an exposed shelf, valley or basin feeding the
interior of a funnel **in one wet component**. Choose a pocket core and mark
landing patches on the surrounding exposed support. Compare unrestricted
in-component reach with routes that stay within a specified distance of the
wall up to the entrance. The [funnel study](feature_and_motif_development_plan.md#surface-approach-to-a-funnel-inside-the-hull)
defines the geometric tests. It also distinguishes valleys in one component
from [distinct components with shared carrier edges](feature_and_motif_development_plan.md#shared-delaunay-edges-of-distinct-wet-components).

For each landing patch $s$, state the starting distribution and measure the
probability $q_s$ of reaching the entrance before detaching or returning to
the ocean. Also measure arrival at the pocket core following such an approach,
with its conditional time. After entry the probe can move away from the wall
inside the pocket. Mark competing pockets and recrossings according to the
declared stopping rule. If a distribution $a_s$ of actual landings becomes
available, $a_s q_s$ gives the contribution via $s$ to successful approaches
per landing. For a probability of reaching the core, use the corresponding
joint success probability. The geometry-only result is conditional on starting
at $s$. A claim of ligand prebinding or an association rate additionally
requires evidence about adsorption, ligand shape and orientation, and arrival
from bulk.

For a discrete walk, mark whether the entrance has already been crossed if
the wall constraint changes there. Let $Q$ contain jumps between transient
states, and let $b_i$ be the probability of success on the next jump from
state $i$. Solve $(I-Q)q=b$ on states that can reach an absorbing outcome,
assigning zero success to states with no path to the target. Average this
field over each landing distribution to produce the map. For comparison,
each disjoint landing bin's equilibrium population is proportional to its
allowed volume in the layer. A shelf can accommodate many probes yet have a
low probability of delivering one to the pocket.

**Solvable control.** Model a finite flat capture strip $0<x<L$,
$0<z<\delta$ anywhere inside the study hull. Let a neutral center diffuse with
constant isotropic diffusivity. The wall at $z=0$ and far end $x=L$ reflect.
Reaching $x=0$ succeeds and reaching $z=\delta$ counts as detachment.
Every point on the wall has a continuous wall-following route to $x=0$.
For landings at $z=0^+$, separation of variables for $\nabla^2q=0$ with
these boundary conditions gives

$$
q(x,0)=\frac{4}{\pi}\sum_{n=0}^{\infty}
 \frac{(-1)^n}{2n+1}\frac{\cosh(k_n(L-x))}{\cosh(k_nL)},
\qquad k_n=\frac{(2n+1)\pi}{2\delta}.
$$

At $L=4\delta$ the probabilities at $x=\delta$ and $2\delta$ are **26.10%**
and **5.51%**. A five-point finite-difference solution with square cells of
width $\delta/48$ gives 0.260988 and 0.055100, respectively. This is an
analytic control for the proposed observable. Its detachment surface lies
inside the finite model. A walk constrained to the wall would require an
explicit detachment mechanism to describe this competition.

## Maximum caliber as an inference experiment

The **principle of maximum caliber** concerns probabilities of entire paths.
Choose a reference path law $P_0$, including the graph, preparation, clock
and stopping rule. Seek the path distribution $P$ that minimizes
$D_{\mathrm{KL}}(P\|P_0)$ subject to normalization and independently measured
constraints $\mathbb E_P[f_k]=a_k$. Only paths supported by $P_0$ are
admissible. Use equilibrium volume fractions and detailed balance for a
reversible experiment, or the measured injection and exit conditions for
a driven one. Timed residence or exchange measurements can constrain the
clock. [Maximum caliber in statistical physics](https://doi.org/10.1103/RevModPhys.85.1115) · [Inferring transition rates on networks](https://arxiv.org/abs/1504.01277)

For a first test, fix the starting node at the pinhole shell's origin. The
area-weighted prior gives a small-exit probability $h\simeq0.03349$. If the
only new constraint is an independently measured fraction $0<f<1$ of small
exits, the minimum-relative-entropy solution multiplies each such path's
probability by $f/h$ and other paths by $(1-f)/(1-h)$. Both conditional
duration distributions retain their prior values. This provides a solvable
test and shows why exit fractions alone cannot determine flight times. For
a fit, reserve a different measurement, such as a dwell-time distribution
or a second preparation, for prediction. Report sensitivity to the prior,
uncertainty and any undetermined rate scale.

## How to carry the study into BenchLab

The [implementation indicator](notebook_laboratory_checkpoint.md#implementation-progress-for-the-two-plans)
uses the five studies below. Each experiment holds the atomic geometry fixed.

| Study and owner | What can start with today's evidence | What qualifies the result |
| --- | --- | --- |
| [Equilibrium weights, #182](../pending_proposals/dfnd_probe_configurational_weights.md) | Reuse the [split regions and five fixed boxes](../pending_proposals/dfnd_probe_configurational_weights.md#split-carriers-and-fixed-boxes). Reproduce the shell ratio and ideal tetrahedron controls. | Bound disjoint regions, check subdivision and recover the shell free-energy and entropy differences. Then verify the [wall area by atom](#wall-area-from-the-change-in-habitable-volume) against the change in habitable volume. Its chemical application belongs to [#151](https://git.uibcdf.org/MolI/topomt/issues/151). |
| [Kinetics in graph steps, #183](../pending_proposals/dfnd_patch_first_passage.md) | Reuse the [area and seam checks](../pending_proposals/dfnd_patch_first_passage.md#free-crossings-on-the-staggered-chamber). Reproduce the frozen pinhole pilot from the origin and both mouths. | Match physical crossing counts and areas on independent controls. Check probabilities, visits, survival and conditional passage times against propagation or sampled paths with error estimates. Recover the three-state waiting and flight controls and the disconnected dumbbell. |
| [In-hull funnel, #184](../pending_proposals/dfnd_in_hull_funnel.md) | Reproduce the analytic strip and freeze a fixture with an independently identified shelf, entrance and core. | Check wall-restricted geometric reach first. Use the qualified walk for the conditional capture map. Compare success, detachment and escape for each landing patch against positive and negative controls. |
| [Diffusive clock, #185](../pending_proposals/dfnd_probe_diffusive_clock.md) | Exercise the reflecting/absorbing interval. A DFN prediction in seconds requires local volumes, calibrated conductances and an independent time reference. | Predict held-out times, report error under refinement and test the dependence on the entrance into each region. |
| [Maximum caliber, #186](../pending_proposals/dfnd_probe_maximum_caliber.md) | Test the analytic two-exit reweighting on the saved prior. Independent fit and hold-out observations for an empirical claim are still needed. | Recover the imposed exit fraction and unchanged conditional durations. Flag incompatible constraints when the prior assigns zero probability. Test a new prediction against the reserved observation and report which parameters the data identify. |

The [shared-edge study, #181](../pending_proposals/dfnd_shared_component_edges.md)
can use the six-atom geometry independently of the walks. A verified
component-to-edge incidence can annotate a surface map. A transition into
another component would require its own traversable passage.

At each probe radius keep the finite component, physical anchors, boundary
policy and supporting patches with every result. Follow a chamber across a
split through its spatial support. A translated graph score can become a
descriptor on a parent feature after these controls. A new topographic motif
also needs a localized, recoverable geometric support. [Feature and motif review](feature_and_motif_development_plan.md#6-review-and-deliver-each-result)
