# Which parts survive a change of chamber boundary?

This is a follow-up on known alternatives. Freeze the [local
partitions](local_windows.md) and their tests before measuring
volumes. Recheck the attached mouths after each cut. Reject a
disconnected chamber, a missing arm, an exchange of mouths or
any duplicated or unassigned piece of free space.

At a probe radius of 0.9375 Å use the original and tighter north
passages. Compare three families in each geometry.

1. Keep west and south at 2.5 Å. Move east and north independently
   between 2.5 and 5 Å. Retain all four admissible partitions.
2. Apply the original local tests to those four, before ranking.
3. For sensitivity, allow every attachment-preserving combination
   of the archived stations, before local tests.

Use the **full** positive rectangular clips of the hull partition.
Every such clip must have one free component. Shared faces have
zero volume. Keep the passage through a face for connectivity.
Check each clip with the reference validator at absolute width
at most $10^{-6}$ Å³. Compare the sum with the whole free volume.
Keep outward bounds in nm³ until display.

For each family and each owner (chamber and individual arms),
record the intersection, union and their difference by clip.
Keep each complete assignment and its volume. Report the volume
of a difference by summing its pieces directly. Compare the
extremes among attainable volumes with the intersection and union.
Check also a pair of incompatible assignments where neither
extreme support is a member. No frequency of inclusion serves as
a probability.

Rebuild the strict Python DFN on the original and tighter models,
including all four buried insertions for the latter. Reconcile
each clip with the volume of the wet regions inside it. Split
contributions at planes as necessary. A witness on a plane
cannot assign its entire region. Require conservation for every
node as well as the whole, and preserve the connection of each
arm to its own mouth. The physical support stays fixed across
the five meshes by strict containment of the extra ball.

As a control take the two-chamber tube at 2.1484375 Å with the
single archived separator at zero. Its two halves must retain
their distinct mouths and have zero variable membership under
this one choice. This tests the accounting. It cannot establish
that the separator is unique among all possible cuts.
