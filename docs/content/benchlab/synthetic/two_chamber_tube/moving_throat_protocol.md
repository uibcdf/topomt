# Can one graph tell where the throat lies?

The symmetric [two-chamber tube](index.md) has its narrowest ring
at the midpoint. Extend it to four equally spaced rings using the
[fixed pair of models](moving_throat_v1.json). Hold every center and
source ID fixed. Put the four large balls on the first interior ring
in one model and on the second in the other.

## Prediction from the balls

The distance from a ring center to a corner is 3.75√2 Å. The ordinary
rings close to a probe at 3.75√2 − 2.5 Å and the large ring closes
at 3.75√2 − 3.125 Å. The latter is the unique limiting plane along
the axis. Moving toward the axis from a free point in any cross-section
preserves clearance from the nearest corner of each ring, by symmetry.
The lateral faces stay covered since the greatest distance to a nearby
corner there is at most √(3.75² + 2.5²) Å, below 2.5 + 2.15 Å.

At 2.15 Å expect a single wet component with two mouths. At 2.20 Å
expect two components with one mouth each. The expected boundary is
x = −2.5 Å for the early throat and x = +2.5 Å for the late one.
Check both radii in both models with the independent all-atom validator.
Require agreement on all native regional witnesses and mouth incidence.

## Estimator and evaluation

Apply the [same three rules](../chamber_with_staggered_arm_closures/graph_boundaries_protocol.md)
at 2.15 Å from the two full mouth supports. Check graph equality using
the four source atom IDs of each carrier as a correspondence, including
multiplicities and terminal membership. Require one wet node per used
carrier for this test. If any carrier splits, stop this comparison.
The graph routines see only the links and terminal sets.

Try a second reading with no distances or positions. Match the two
radii by carrier identity on the same mesh. Label an open node by
the sole mouth of its surviving component at 2.20 Å. Associate that
mouth with an open end by overlap of incident carriers. Leave missing
or ambiguous assignments unresolved. Record the open crossings lost
between these two sides. Avoid choosing any further probe after scoring.

Only then use the ring planes for scoring. Classify each carrier lying
in one closed half from its corners, setting straddling carriers aside.
Record correct, incorrect and undecided nodes including the terminal
supports. Compare the two reference partitions in common node IDs. If
the open graphs agree and the partitions differ, no deterministic rule
using only this graph and the indicated terminals can recover both
partitions on those same IDs. Count this as a limit of that input.
The two-probe test assumes an available cut between closure thresholds.
