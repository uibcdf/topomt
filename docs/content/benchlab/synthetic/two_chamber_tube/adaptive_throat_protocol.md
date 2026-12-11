# Find a separating probe from the open graph

The [moving throat pair](moving_throat.md) used an informative second
probe supplied in advance. Here we supply only the initial 2.15 Å
probe and the ability to query the same strict DFN at larger radii.
The search sees finite components, the carriers of their wet regions
and the two mouths. No plane, point, atomic radius or previous result
enters the search. Coordinate geometry remains necessary to construct
each graph and to check it independently.

## Search and stopping rule

Start with one connected component and two disjoint mouth supports.
Count on at most one wet region per carrier. Canonicalize each carrier
by its four source atom IDs. Keep opening identities by containment of
their incident carriers in the original mouth supports. Require one
descendant per original mouth while both remain open. Retain ambiguous
identity or a split carrier as an unresolved study.

Double the initial radius until the original mouths no longer share
a component, up to four doublings. An overshoot with one or both
mouths lost is allowed as an upper bound. Bisect between the last
connected probe and the first failing one until the width is at most
2⁻²⁰ nm. Accept the upper endpoint only if two components still have
one original mouth each. Return an unresolved result if separation
cannot be distinguished from a competing event within the budget.
Record every probe, the state and the identities that survived.
Use the same mesh and the strict Python backend throughout.

Transfer the two component labels at the selected probe to the original
carriers. Keep losses undecided. Report direct crossings between the two
surviving sets separately from links incident on lost nodes. Compare
with the construction plane only after selecting the probe. No filling
of missing labels or adjustment of the probe to improve a score.

## Controls and acceptance

Use the two registered four-ring models for development. For the late
model, independently bracket the loss of node 15 using wet carrier
membership. Overlapping intervals alone leave the order unresolved.
Check whether the all-atom geometry can prove the order or equality
without inferring it from rounded radii.

Freeze the search before applying it to the [five-ring model](adaptive_throat_v1.json).
Use the parent's corner offsets, ordinary radii and source order.
The extra ring and smaller large atoms change the network and the
limiting radius. The predicted threshold for each tube is the distance
from the axis to a corner minus the largest ball radius. The terminal
rings stay open. Check both selected endpoints against this threshold
with exact squared distances. Require the independent all-atom reference
to match component ownership for every wet-region witness and the
number of openings per component. Check the tetrahedra that disappear
across the bracket separately. Count wrong, undecided and correct
assignments, including the four original terminal nodes where applicable.
Report the number of probe queries, timing and the effect of the former
2.20 Å choice on the transfer as a separate diagnostic.
