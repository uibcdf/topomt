# Evaluating a pose against a resident region

**26 December 2026.** Pre-implementation protocol for the analytic controls of
[Forgejo #39](https://git.uibcdf.org/MolI/topomt/issues/39).
The [evaluation contract](../topography_conceptual_contract.md#7-contextual-contact-and-occupancy-evaluations)
and [G3 definition](../topography_implementation_route.md#2-bounded-gates-and-dependencies)
govern this first case. See the [chamber results and repeat use](#what-the-tube-measures)
for the extension to registered axial cuts. These controls use supplied balls, a single frame,
nonperiodic Cartesian coordinates and an explicit common frame convention.

## Record and ownership

Keep the target feature ID, original occurrence and frame, mesh, component
and query keys, probe and reference input with both its coordinates and
unexpanded radii. Record the external pose ID, ordered participant atom
indices, named memberships, original frame if known, input coordinates
and supplied vdW radii in nm, alignment, correspondence and method version.
Hash these pose inputs for comparison. Every request evaluates its own
pose. There is no current-pose cache. Keep earlier outputs detached from
editable pose arrays and from subsequent evaluations.

Use the positive-area wall for delimiting atoms. Record pairs at or below
the supplied distance cutoff in the two original index spaces. A declared
self-map requires the same position and radius. Deduplicate participant membership
in the union, keep each group's pairs and exclude a mapped self-pair.
Equal integers in independent index spaces establish no correspondence.
Check the squared distances and equality in rational arithmetic on the
received values. This predicate belongs to the captured DFND support.

## Volume algorithm and acceptance bounds

For a registered strict wet parent take the union T of its full resident
tetrahedra once each. Record shared carriers. Two different wet features
can have overlapping or equal T. Never add their occupancies. The
definition does not extend to an arbitrary cut through a chamber.
Let A include **all** reference balls in the captured input, including
intruders. Let B contain all selected pose balls. Use the same T twice.

1. Compute U = vol(T outside A) and V = vol(T outside the union of A
   and B). Use zero probe expansion in both integrations. The probe
   selects the carriers only.
2. Build rational power cells on each original tetrahedron. The closest
   site in power distance decides exclusion. Integrate positive power
   by the existing bounded edge flux, with all local pieces contributing.
   Overlapping and coincident balls enter the union once. Skip subtraction
   when all pose balls provably miss the tetrahedron's interior.
3. Enclose the occupied volume by [U.low − V.high, U.high − V.low].
   Enclose its fraction by [1 − V.high/U.low, 1 − V.low/U.high] when
   U.low is positive. Intersect with the physical ranges. Outward round
   only the results. Retain unresolved intervals crossing zero unless
   support proves zero. A proven empty reference has undefined fraction.
4. Require an absolute interval width of at most 1e−12 nm³ for volumes
   or 1e−12 for the fraction **and** at most 1e−9 relative to the lower
   bound for positive values. Require enclosure of the independent
   analytic reference. Report a midpoint only on success. Preserve
   exact structural zeros separately. No sampling or tolerance-based
   contact joins are used.

## Independent checks before wider use

Use a box with eight small identical corner balls. Its empty volume is
the box minus one whole sphere. Check a disjoint pose, one internal
sphere, a sphere cut by the box face, a covering sphere, coincident
centers and the union of two overlapping equal balls using the spherical
lens formula. Test a hidden reference site, a zero denominator and
rounding near zero separately. Change the participant pose and the
reference geometry independently. Reject malformed quantities, maps,
multiple frames, unaligned coordinates and periodic requests.

Preserve the distinction between a computed zero, an unresolved bound,
an undefined ratio, an unrequested measure and unsupported support.
Operational failures propagate. They must never produce a zero result.
The wider participant lifecycle, provider capabilities and protein
qualification remain separate.

## First public evaluation

The [implementation](../../topomt/dfnd/feature_pose.py) and
[executable example](../../docs/content/user/reading_topography.md#what-does-a-separate-pose-occupy)
implement this definition for a strict wet parent. The contact list also
supports a registered axial chamber. The [tests](../../tests/test_feature_pose.py)
enclose the box, cap, lens, concentric octant and tube references at the
requested widths. They check inclusive cutoff equality, overlapping groups,
changing pose, changing reference, attribution after reload and a forced
integration error. With `include_occupancy=False` the integral is skipped.

For the original tube at 0.215 nm the box volume is 9/16 nm³. Remove one
sphere of radius 1/4 and one of radius 5/16, then add two lenses at center
separation 1/2, all lengths in nm. The eight actual overlaps are quarter
lenses. A pose ball of radius 0.1 nm at (−0.3125, 0, 0) is wholly inside
the remaining 0.372494109 nm³. The fraction is approximately 0.01124525.
The left chamber and channel yield four pairs at 0.58 nm. The right
chamber yields zero. Neither chamber receives the parent's occupancy.

The two 1.4 Å `separated_gates` pockets share two resident carriers.
Whole-carrier fractions alone cannot establish which pocket a fragment
occupies locally. Before using this for a subpocket, specify how to clip
the empty volume, account for shared carriers and validate the answer
against an independent spatial partition. Retain this whole-carrier
definition as its own observable.

## Interior chambers in a series

**27 December 2026.** For a [registered chain](registered_axial_chambers.md#registering-the-complete-chain)
use both oriented half-spaces of the interior room. The original
`axial_chamber_power_flux_v1` integral applies to their intersection.
Scale both offsets independently for the reference and pose lattices.
Rebuild the clipped facets even if no tetrahedral vertex lies inside
the room. On the unit simplex the slab $1/4\le x\le 3/4$ avoids all
four corner balls of radius 1/8. Integrating $(1-x)^2/2$ gives
$13/192$ in either cutting order.

The [tests](../../tests/test_serial_chamber_geometry.py) check this
bound and the four-room sum of each integral on both meshes. The test
ball at the central portal is wholly free of the atoms. It contributes
two equal hemispheres to the interior rooms and zero to the end rooms.
An evaluator saved before this extension restores its optional single
plane as an empty or one-element sequence. The parent sharing guard
and the distinction between pose space and probe-center volume remain.

## Chamber and reuse protocol

**26 December 2026, before implementation, baseline `b459ee7b`.**
Use the oriented cut already validated by the registered `PartOf`
relation. For side H of a channel use T intersected with H for **both**
integrals. Keep every positive-volume piece of the parent's carriers
on that side, including space inaccessible to the probe center. A
carrier crossing the plane contributes only its clipped portion.
Keep the contributing and split tetrahedron IDs. Measure the clipped
reference volume separately from the existing center-volume certificate.
Check the original plane in nm in both integer lattices, whose scales
can differ when a pose is added. The common plane has zero volume.

Preserve whole-carrier G3 results on parents by default. Decline
exclusive occupancy when a different wet component also uses one of
the carriers. Apply this guard to all chamber measurements and test
the explicit parent guard on `separated_gates`. Contacts can still be
measured. Never assign an unsupported subregion the parent's value.

Use the previous tolerances for every positive measure. Check both
volume sums independently. Fractions have different denominators.

* At 0.215 nm split the original tube and the offset ring at their
  known x coordinates (0 and 1/32 nm). Each half-box of length d has
  cross section 9/16 nm². Subtract half of each original sphere volume
  and add one complete lens at separation d. These two geometries have
  no dry carrier of positive volume. Check left, right, tangency, a
  centered ball and a displaced ball against spherical cap volumes.
* In the buried-site control five wet tetrahedra cross x = 0. A ball
  of radius 1/1024 nm displaced by half its radius fits strictly in
  the center space because 3/2048 nm is less than the clearance margin
  at the throat. Use the same cap calculation for the numerator. Test
  the denominator against the whole resident integral, allowing the
  carrier set to differ from the original tube.
* Prepare a reusable evaluation on a detached reference, retaining
  its original support, wall indices and per-carrier empty bounds.
  Never cache poses. Compare repeated and fresh calls, reordering,
  reload, changed placement, overlapping balls, invalid mappings,
  contacts alone, attribution and detached reads after registry edits.
  Measure preparation separately from the cost of another pose.

## What the tube measures

The [chamber tests](../../tests/test_chamber_pose.py) apply the protocol
above to the [BenchLab tube](../../docs/content/benchlab/synthetic/two_chamber_tube/chamber_atom_roles.md#how-the-cut-and-the-mesh-affect-occupancy).
The parent keeps `resident_carrier_power_flux_v1`. For
`axial_chamber_power_flux_v1`, verify the occurrence, parent and child
support keys, oriented plane and core witness through the existing
wall reader. A carrier entirely on the other side, or touching the
plane alone, contributes nothing. Retain the positive-volume portion of
a straddling carrier. Reconstruct free vertices after clipping each
power cell, including new vertices on the cut. A pose tangent to a
clipped carrier removes zero volume there.

At 0.215 nm, center a 0.1 nm sphere on each throat and compare with
the spherical caps. For a sphere of radius r the cap of height h has
volume π h²(r − h/3). Moving the center by δ along x gives heights
r − δ and r + δ while |δ| ≤ r. The two clipped occupied volumes sum
to the parent within the original interval budget. The two reference
volumes do too. The measured fractions in [the reader](../../docs/content/user/reading_topography.md#how-does-a-pose-divide-between-chambers)
use each chamber's own denominator.

| Control | Whole U in Å³ | Left U in Å³ | Right U in Å³ | Split resident tetrahedra |
| --- | ---: | ---: | ---: | ---: |
| Original | 372.494109 | 186.247054 | 186.247054 | 0 |
| Ring at x = 1/32 nm | 373.245872 | 202.605138 | 170.640734 | 0 |
| Four buried sites | 305.993913 | 152.996956 | 152.996956 | 5 |

In the last control the physical box, wall and union of reference balls
are unchanged. The mesh has 41 full-dimensional tetrahedra. For each
half-box, [integrate the zero-probe diagram](../../devtools/benchlab/junction_profiles.py)
over the whole section, then partition it by all 41 tetrahedra and
sum independently by wet and dry membership at 0.215 nm. This check
uses a separate triangle integration and the same captured mesh and
wet labels. Both sums together recover the analytic box-minus-balls
value. The 28 dry carriers include 66.500196 Å³ of empty space in total.
The 13 resident carriers give the reported denominator. In all three
controls the sphere occupies 4.188790 Å³, half on each side.

**Implication for #39.** Compare pose fractions at fixed reference,
probe and support. A higher fraction across meshes can reflect a smaller
carrier set even with identical physical walls. If the scientific
question requires invariance to inserting buried atoms, define and
verify a separate common spatial support before comparing. Keep the
resident observable identifiable. A half-box is a control for this tube.
It supplies no general rule for assigning dry void space to a pocket.

The [fixed-window study](fixed_space_pose_study.md#tube-results)
checks this distinction for both the denominator and a sphere near
the wall. Its [two-pocket control](fixed_space_pose_study.md#does-a-partition-in-space-identify-the-pocket)
also separates a spatial fraction from reach by either probe body.
These are developer controls for the choice of observable.

Use `allow_shared_carriers=False` for a parent requiring exclusive
carriers. At 1.4 Å both `separated_gates` pockets then report
`unsupported` with the two shared IDs and retain contacts. A chamber
always requires exclusive parent carriers, even when a shared carrier
would lie outside the selected side. `clipped_tetrahedron_ids` records
an ordinary split at the chamber plane separately. Unsupported occupancy
and a requested contact-only evaluation have distinct statuses.

## Repeated poses

The [prepared reader](../../tests/test_feature_pose_evaluator.py)
captures historical IDs, input, relation, wall atoms and optional
empty-volume bounds by carrier. Reordering poses, changing the unit
context, renaming or removing a feature after preparation and reloading
the reader preserve the reference. Preparing a new reader goes through
the registry again. Each call validates the pose, rebuilds the pairs
and, when requested, integrates only carriers reached by an exposed
pose ball. The preparation and each completed evaluation have their
own attribution.

**26 December 2026, source timing on Ixtlilton.** Use `MolI_dev@3.14`,
one low-priority CPU, SciPy/Qhull and the Python backend. Call
`tests.test_chamber_pose._tube('original')` once. Outside the timer
prepare a 0.1 nm pose ball, ID `ball`, cutoff 0.58 nm. For each row
time `topo.get_feature_pose_evaluator(parent, include_occupancy=...)`
once. Move x through −0.3125, 0, 0.3125 and −0.3125 nm with y = z = 0.
At each x time the direct channel call then `reader.evaluate` with
`perf_counter`. Check equality of pose keys, contact records, occupancy
records and intervals after every pair.

| Request | Preparation (ms) | Four direct calls (ms) | Four calls after preparation (ms) | Total direct → prepared (ms) |
| --- | ---: | --- | --- | ---: |
| Contacts | 272.688 | 258.741, 266.617, 279.443, 254.188 | 2.675, 2.531, 2.418, 2.719 | 1058.989 → 283.031 |
| Contacts and volume | 488.621 | 835.869, 648.944, 770.292, 795.274 | 337.607, 130.780, 231.574, 335.488 | 3050.379 → 1524.070 |

The totals include the one preparation on the right. Peak process RSS
was 182,892 KiB for all three controls and this timing sequence. This
single ordered sequence on twelve reference atoms measures reuse on
the synthetic fixture. Protein throughput remains unmeasured here.
