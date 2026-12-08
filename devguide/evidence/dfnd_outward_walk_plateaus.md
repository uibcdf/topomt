# Can level steps alone recover a route through the construction origin?

The first execution of the [strictly ascending walk](../../docs/content/benchlab/synthetic/branched_tube_y/outward_walk_v1/protocol.md)
gave the known Y origin zero successful traffic from each entry. This
follow-up was designed after observing that result. Keep the original
transition rule and its mass table as the primary experiment under #179
and #183.

Use the original edges and original distance to the entry. From the origin
to each remote mouth, minimize the number of decreasing steps, then the
number of equal-depth steps, then the number of hops. Retain a witnessed
path and the depth of every visited region. A strictly ascending prefix
from a source patch can always reach the origin, by the definition of the
distance. The boundary convention allows continuing past an incident
destination patch until the walker chooses an exit. This makes the suffix
a test of reachability on the original graph.

Evaluate the bent midpoint in the same way. For each terminal trap of the
original walk, test whether it could reach *any* remote mouth with level
steps and zero decreasing steps. Report the injected probability mass that
arrived at such traps. This is a reachability diagnostic. Predicting exit
fractions for a walk that actually allows level steps would also require
specifying its reversible transitions within every level.
