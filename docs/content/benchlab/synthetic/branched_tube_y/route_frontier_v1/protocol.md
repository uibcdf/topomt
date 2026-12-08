# Where does a route lose the choice of exit?

Use the final 71-region graph of the [pruned walk](../pruned_walk_v1/protocol.md)
on the 2.4 Å Y. Its result SHA-256 is
`88b37f0379693c62c6d408f0fba6c178a18c2219755d06ee3342712fea872226`.
Enter through α (east), allow equal or increasing distance from α, and
absorb on crossing a β (west) or γ (north) hull patch. Preserve the
original entry distribution, patch votes and random stream.

1. Traverse directed transitions from the entry. Traverse their reverse
   from β and γ separately. A region belongs to successful routes to a
   mouth exactly when both the entry and that destination are reachable
   in the respective traversals. List the shared and two exclusive sets,
   with their connected pieces under undirected adjacency. Shared
   membership means some route to each exit can visit the region.
2. Find every directed crossing from the shared set to each exclusive
   set. Retain both endpoint IDs, depths and patch multiplicities. Also
   allow a walker to start in an exclusive region or to absorb directly
   from a shared region. After a walker enters an exclusive set, every
   subsequent region has the same destination. Equal-depth neighbors
   can visit each other and must have identical reachable exits.
3. Replay the 10,000 walkers with seed 20261209. Count each region once
   per trajectory and record its eventual mouth. Count the first crossing
   into an exclusive set for every applicable walker. For each mouth
   check that boundary crossings, direct absorptions from the shared set
   and starts in the exclusive set account for all exits. Report any
   possible membership or boundary missed by the finite sample.
4. Identify the shared endpoints supplying each exit and any endpoint
   supplying both directly. After selection, compare with the construction
   origin and the distal landmarks. Remove the shared-side boundary nodes
   from copies of both the retained and the full undirected DFN. Test
   whether the three complete mouth supports survive in distinct pieces.
   This evaluates how far a directed choice of exit localizes a junction.
