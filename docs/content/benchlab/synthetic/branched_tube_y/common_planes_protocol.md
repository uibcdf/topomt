# Do the two cuts still disagree on the same planes?

**Follow-up fixed on 16 December 2026, before the common-plane run.**
Keep the [previous supports](cut_protocol.md) of 7 and 8 regions on the
2.4 Å Y. They use the same three physical openings and signed coordinate
axes. Keep the 31-region band as the previous broad comparison. The
two smaller cuts are the only comparison here.

## One grid per mouth

Let $s$ increase along the outward signed axis. Let $M$ be the least
$s$ among the vertices of the original mouth triangles. Set $L$ to the
supremum of $s$ over every free region outside the residual arm.
The earlier bounds on $L$ agree to displayed precision for east and
north. In the west they are about 3.790 and 3.813 Å. Recompute the
bounds and identify the full regions that set them. Retain any ties.

Use the same planes $s=M-k\Delta$, with positive integer $k$, for both
cuts. Scan outwards, starting strictly beyond the upper bound on $L$.
Keep the first of two consecutive single-piece sections, both strictly
below $M$. Save missing pairs and failed samples. Try $\Delta=1$ and
$0.5$ Å, then $0.01$ Å. Predict that the first two grids hide the west
difference. The fine grid should distinguish it if the sections remain
connected. Compare with the [earlier sweep](cut_extent.ipynb) at the
same two coarser spacings.

## Remove the grid

A section can qualify under this rule only beyond all competing support.
This is a conservative requirement. It can exclude a useful gate even
when a probe has already entered a recognizable arm. For each signed
direction bound $L$ outwards at 48 binary fractional bits in nm.
Choose the next strictly larger dyadic level as the test gate. Verify
that it precedes the complete mouth and that it gives one connected
section. Repeat 0.5 Å farther out. Require a bracket narrower than
$10^{-8}$ Å. Avoid any monotonicity assumption about section counts.

Separately try to prove **one connected piece at every level** from
the lower enclosure of $L$ to 0.5 Å beyond the test gate. Work with
the edges of the independently checked power cells. Every free point
on a slice can reach a free slice vertex in its own cell by following
a direction of nondecreasing squared distance to the owner. A slice
vertex lies on an original edge. Check that every possible free edge
point can reach a common free point at its height. Use exact segment
or convex bounds. Allow at most six bisections of a height interval
and eight of an edge fragment. Preserve a failed sufficient test as
unresolved. Test a control where two connected end sections hide an
intermediate split.

## Compare the resulting space

Use the original atom set for every restriction. Require a connected
central part with no original opening, and one connected outer part
reaching its own opening for each arm. Compare the free volume assigned
differently by the two cuts. Count a shared box once. For the limiting
planes also bound the effect of moving each face within its bracket by
the full volume of the possible boundary layers. Require uncertainty
below $10^{-6}$ Å³. A common sampled box alone cannot establish
identical limiting support.

Check the original graph and volume identities. Keep the known center,
distal probes and terminal names out of the plane selection. Inspect
them only after the spatial comparison. Preserve the earlier center
failures and the 1.4 Å two-terminal bend control. This experiment
does not select a new center or change the public classification.
