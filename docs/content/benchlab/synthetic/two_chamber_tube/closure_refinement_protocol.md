# Resolve a short interval between competing closures

Keep the [initial search](adaptive_throat_protocol.md), its 20 observations
on each [registered tube](mouth_competition_protocol.md) and its original
decision intact. This second pass tests whether **new graph queries** can
reveal an intervening state. The initial four controls are known. Use two
additional perturbations to test transfer and the stopping limit.

## Rule fixed before replay

Work in nm with one strict Python worker on the original mesh. Use only
the two initial mouth supports, the two bracket endpoints and observations
of connected groups and incident carriers. Start only if the lower state
has one group and two original mouths, and the upper state has two groups
with just one surviving original mouth. Leave all other first-pass outcomes
unchanged. Retain the one-wet-region-per-carrier restriction.

Ask for the midpoint, at most **eight** times. This buys up to a factor of
256 in resolution without scanning the rest of the radius range.

- One group still reaches both mouths. Raise the lower bound.
- Two groups share a total of one mouth, the same survivor as above.
  Lower the upper bound.
- Two groups each retain a distinct original mouth. Stop and select that
  observation. Transfer sides as in the original study.
- One group has only the surviving mouth. Stop with mouth loss witnessed
  while both rooms still communicate on the checked tube. Leave sides open.
- Stop unresolved on ambiguous identity, unsupported groups, lack of
  floating-point progress or exhausted budget. Never infer equality from
  a finite search. Never convert a missing wet region into a side label.

## Controls and independent checks

Start from the same early four-ring model at 0.215 nm. Set the four left
atom radii to the throat atom radius plus the indicated offset. Keep the
others fixed. The original cases include ±2⁻¹⁰ nm, zero and −2⁻²⁵ nm.
Expect no extra queries on the two resolved orders, an unresolved
coincidence and recovery of the narrow two-mouth split. The additional
controls use +2⁻²⁵ nm (reverse order) and −2⁻³⁴ nm (a split far below the
final step size). Expect an intervening one-mouth connected state in the
former. In the latter a sampled separation is valid if observed. Otherwise
report the uncertainty.

Freeze every probe and decision before revealing the plane geometry.
Use the independent all-atom checker at both final bounds and at any
intervening observation used to settle the order. Require matching wet
owners, hull patch incidence, both room centers and axial clearance.
Bracket the first threshold with exact squared distances. In every
nonzero gap check the geometric midpoint of the two thresholds separately
after selection. The midpoint and the earlier study's withheld probe are
unavailable to the decision rule. For a selected split check every
surviving side, every loss and the original links between sides. Keep
new and previous observations distinct. Changes to public DFND or feature
registration require separate review.
