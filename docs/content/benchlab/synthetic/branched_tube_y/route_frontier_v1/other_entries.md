# Repeat the route partition from the other two mouths

Keep the 2.4 Å atomic Y, its original region IDs and the three physical
openings. The eastern run identified region 55 as a direct choice between
the two exits and a larger boundary separating the three mouths of the
original graph. Test how much of that observation persists with a different
entrance.

Use each mouth as the source in turn. Recompute minimum distances from
that mouth on the full graph. Keep every region with a nondecreasing
route to either of the two other exits. Verify this set against a reverse
traversal from the exit patches. Preserve every surviving source and exit
patch and use it with the same weights and stopping rule as the eastern
experiment. Inject 10,000 walkers per source with seed 20261208 plus its
opening ID. Compare their integer counts with the possible node and edge
memberships under the [eastern protocol](protocol.md). Do all inference
on the original individual region IDs.

For each source report the shared and two exclusive sets, every crossing
from shared to exclusive and any shared absorption. Test the removal of its
shared-side endpoints on both the retained and the full undirected graph.
Compare those endpoint sets across entries and compare, separately, the
regions with an immediate choice of both exclusive destinations. A node
pruned for one entry has no assignment for that entry.

For a possible arm ending at mouth $a$, test a more restrictive agreement:
the region is shared when $a$ is the entry, and exclusive to $a$ from
both other entries. Record all such regions, all survivors with inconsistent
roles and all regions missing in at least one run. After the inference
inspect the known origin and distal arm anchors. Hold the membership rule
fixed even if the three entries do not identify the same junction.
