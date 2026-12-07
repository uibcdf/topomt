# Thermodynamics and kinetics of a probe on the DFN

Two chambers of equal volume can accommodate a neutral hard probe equally
well even if it takes a long time to pass through the throat between them.
Likewise, two points on the same exposed wall can both have a route into a
pocket and give very different chances of reaching it before escape.
This study asks what geometry alone can tell us about these observations.

**Development plan, 2026-12-06.** The two-mouth walk has been calculated on a
frozen strict DFN. The shell volumes below come from the independent geometric
validator. Rates in seconds, capture maps and maximum-caliber inference are
proposed studies. The [feature and motif plan](feature_and_motif_development_plan.md)
provides the anchors, volumes and routes on which those studies depend.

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

For a candidate physical clock, use symmetric conductances $g_{ij}$ in volume
per time and rates $k_{ij}=g_{ij}/V_i$. Detailed balance then gives time
occupations proportional to $V_i$. Multiplying every conductance by the same
factor inversely scales all times while preserving both populations and
splitting probabilities. Specify diffusivity, including its treatment across
probe radii. Test dependence on the entry patch into a node, waiting-time
distributions and robustness to spatial refinement. Seconds need an independent
diffusion reference with the same preparation and boundary conditions.
[Brownian escape through a small opening](https://arxiv.org/abs/math-ph/0412048)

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

| Delivery | Acceptance on synthetic controls |
| --- | --- |
| Equilibrium and occupation | Recover the shell volume ratio with the validator bounds and invariance of chamber weight under subdivision. Replay the pinhole counts from an interior seed and from both mouths. Record source, normalization and uncertainty for each quantity. |
| Kinetics in graph steps | Solve finite first-passage equations and check them against propagation or sampled paths. Recover the two-mouth crossing probabilities and conditional-time symmetry, the three-state waiting and flight times, and the disconnected dumbbell result. |
| Wall-following access and component neighbors | Check the finite strip and the independently located funnel core. Map successful routes and failures on their actual patches. Exercise separate-component edge incidence on the six-atom case in the [implementation plan](feature_and_motif_development_plan.md#shared-delaunay-edges-of-distinct-wet-components). |
| Diffusive times and maximum caliber | Compare a proposed clock with an analytic diffusion problem, then make a prediction on a held-out geometry or preparation. Test the single-exit reweighting before fitting multiple constraints and publish the independent observations used for the fit. |

At each probe radius keep the finite component, physical anchors, boundary
policy and supporting patches with every result. Follow a chamber across a
split through its spatial support. A translated graph score can become a
descriptor on a parent feature after these controls. A new topographic motif
also needs a localized, recoverable geometric support. [Feature and motif review](feature_and_motif_development_plan.md#6-review-and-deliver-each-result)
