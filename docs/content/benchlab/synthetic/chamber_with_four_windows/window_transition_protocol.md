# Reserve a contraction and a reopening beyond the same chamber

The [multiscale experiment](window_scales.md) leaves a 5 Å interior
section tied with the 10 Å construction window. A local constriction
can lead back into a broad part of the chamber. Test whether the
next constriction continues to narrow along the supplied outgoing
leg. Keep the two paired apertures and both multiscale arms as
development cases.

## Freeze the observable

Use the same square sections, probe, area bounds, two shoulder
checks and persistence at one and two probe diameters. Order the
sections away from the core on the first straight leg at `1/16 nm`
spacing. Find local minima of sampled area using the two immediately
adjacent samples. Include the narrow sections rejected by the volume
test when finding neighbors. They describe the arm too.

At a persistent section require three consecutive minima with
strictly decreasing area, with the candidate in the middle. Each
strict comparison needs disjoint bounds in the claimed order.
A proven contradiction excludes the pattern. A missing neighbor
or undecided minimum cannot certify the pattern. Stop at the first
possible minimum on either side, including an uncertain one.
Keep unresolved competitors in the earlier interval area ranking.
Select only a supported station smaller than every other possible
one. The output describes a sampled contraction. Preserve every
admitted extent on the Channel regardless of that ranking.

On the development arms check whether the 10 Å station survives
without the 5 Å rival and the repeated 10 and 20 Å pair still ties.
Retain the paired 7.5 and 17.5 Å ambiguity and check whether the
censored 20 Å section can still block the widened case.

## Reserve the two arms

Build a `1/4 nm` lattice with inclusive bounds
`[-2,10] × [-2,2] × [-1,1]` in lattice units. Assign lexicographic
indices before removing axial vacancies from the origin to
`(-2,0,0)`, `(0,2,0)`, `(0,-2,0)` and `(9,0,0) → (9,2,0)`.
Use a `3/32 nm` probe and `1/8 nm` atoms except for the two caps
above and below the origin and the four cardinal atoms of each
specified ring.

| Site along the first leg (nm) | Atomic radius (nm) |
| --- | --- |
| Central caps and ring at 1/4 | 1/16 |
| 3/4 | 13/128 |
| 1 | 3/32 |
| 3/2 in the contracting arm | 9/64 |
| 3/2 in the reopening arm | 3/32 |

The construction box ends at `5/4 nm`, the first ordinary ring
after the enlarged two-ring space. All other box limits are
`±1/4 nm`. The ordinary ring at `1/2 nm` is the interior rival.
Keep the reference box and section labels out of the ranking.
Save both predictions before checking either partition.

## Decide what the test can establish

Require selection of `5/4 nm` in the contracting arm and abstention
in the reopening arm. Check that the changed expanded atoms miss
the entire box, that all four paths are free and that the direct
chord to the turned exit is blocked. Compare both cuts in each
arm with the independent all-atom checker and both strict DFND
backends on the same mesh. Require identical mouth assignments,
positive missed volume at the interior rival and connected volume
bounds of width at most `1e-9 nm³`. Check that the public Channel
retains both extents, their common, possible and disputed volume
intervals, and its original state.

The paired change tests sensitivity to geometry outside a fixed
chamber. Even a successful contraction signal cannot by itself
establish a unique physical boundary or authorize child registration.
