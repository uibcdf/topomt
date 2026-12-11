# Can the crossing graph locate a boundary between two targets?

Keep the coordinates outside the estimator. Give it one connected,
undirected finite graph with a positive integer multiplicity for each
link and two nonempty disjoint sets of nodes A and B. Count each
permeable patch or coplanar seam once. Omit hull crossings. A shared
ocean would provide a shortcut. No volumes, lengths, atom IDs, coordinates
or reference labels enter any of the three calculations.

## Three measurements on the same graph

1. **Flood from A and B.** Compare the minimum hop counts from the two
   complete sets. Keep ties even when the two fronts visit a node in
   different orders. A front can also meet the other across an edge.
2. **Separate A and B.** Minimize the number of crossings cut, keeping
   all of A on one side and all of B on the other. Count parallel links
   separately. Record both extreme minimum cuts. A node belongs to a
   side only if every minimum cut puts it there. Preserve the entire
   ambiguous set. The minimum concerns edges, with no deletion of nodes.
3. **Drive a unit potential difference.** Fix A at one and B at zero.
   Give each crossing unit conductance. Solve the harmonic equations
   exactly, compare with the sparse solve, and check current balance at
   every free node. Record link currents, total current and resistance.
   Compare voltages with one half, retaining exact ties. Voltages also
   describe first-hit probabilities in this closed finite experiment.
   Do not count the same walk twice as independent evidence.

Report the three partitions separately. Keep mixed and tied assignments
without majority voting. Verify the minimum-cut extremes against direct
enumeration on small graphs, including parallel routes, a unique narrow
link, and a chain with equally good cuts. Reverse terminals and relabel
nodes to guard against arbitrary tie breaking. No tuning or public
classification follows from either case.

## Two tests with different information

- **Staggered chamber.** Use the [stored branch graph](branch_attachment.md)
  at 0.9375 Å from the original 1.337890625 Å selection. The other four
  observations repeat this graph and the same targets. Use the center
  footprint for A and the second span in each arm for B. These two
  *inputs* came from spatial anchors. Inspect the first footprint only
  after solving. Compare its members with the known placement of the
  surviving branch (E1 outside, N1 inside). A whole-span decision requires
  every member to favor the same side strictly. This tests the branch,
  not the spatial extent of each open parent. Check the voltage against
  the archived first-passage values on these starts, where ocean escape
  before either target was impossible.
- **[Two-chamber tube](../two_chamber_tube/index.md).** Use the strict
  Python graph at 2.15 Å. Seed only the two complete mouth supports as
  returned by the graph. Recompute the independent 2.15 Å topology
  reference and check it against its archive. After solving, use the
  known middle ring at x = 0 to orient the mouths and compare every
  tetrahedron lying in one closed half with the indicated side. Report
  any straddling carriers separately. Report correct, wrong and undecided
  nodes for each method. Check whether the middle plane is a minimum
  cut and whether it is unique when the reference defines a complete
  partition. This tests localization on another network. It cannot
  establish automatic selection of chamber seeds in the first case.

Time repeated calculations on the captured graphs separately from graph
construction, attribution and independent validation. Retain the exact
reference calculation even when it costs more than a numerical solve.
