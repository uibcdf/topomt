# Uphill and downhill fugitive walks

Use the original 85-region strict DFN of the 2.4 Å Y and the physical mouth
patches in the [three-entry experiment](../route_frontier_v1/other_entries.md).
Fix α (east) as the target. Compute the minimum interior hop distance to its
complete support on the original undirected graph. Adding the last ocean
crossing to every distance leaves every allowed interior move unchanged.

Inject 10,000 walkers uniformly over the physical patches of β (west), then
10,000 over those of γ (north). Allow equal or decreasing target distance,
with one vote per admissible patch. Only crossing a patch of α absorbs a
walker. All other hull crossings are excluded after injection. Run on the
complete graph without pruning or a step cutoff. Use seed 20261208 plus
100 times the source opening ID plus the target opening ID.

Check absorption from every region by reverse reachability. For each source
record the number absorbed, route lengths in interior hops, region visits
counted once per trajectory, observed interior transitions and route support.
Retain an example and a digest of the ordered sampled routes. Compare each
source's exact node and edge supports with the reversed successful uphill
routes from α to that mouth. Count the crossings from the exclusive segment
into the shared segment, including trajectories visiting 55. Report finite
sampling omissions. A fixed destination permits measuring route use conditional
on the chosen entrance and destination. An unconditional choice between β and
γ requires its own boundary law.
