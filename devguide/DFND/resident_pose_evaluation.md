# Evaluating a pose against a resident region

**26 December 2026.** Pre-implementation protocol for the analytic controls of
[Forgejo #39](https://git.uibcdf.org/MolI/topomt/issues/39).
The [evaluation contract](../topography_conceptual_contract.md#7-contextual-contact-and-occupancy-evaluations)
and [G3 definition](../topography_implementation_route.md#2-bounded-gates-and-dependencies)
govern this first case. These controls use supplied balls, a single frame,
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
