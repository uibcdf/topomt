# How far into the tube does a terminal opening project?

**Exploratory follow-up to the [paired cuts](bend_sections_protocol.md),
16 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The first study is already known. At 1/256 of total arc length from
each end, both secants miss the first mouth and reach the last. Keep
these four observations separate from this follow-up. Freeze the rule
before checking more candidate positions.

For each end use stations at $k/1024$ of the route length from that
end for $k=1,...,32$. Recompute both secants at each station with
the original clipping convention. For each direction choose the
sign that puts the terminal point behind the transverse plane.
Project the entire corresponding free opening onto this normal.
Report an outward interval in nm for the furthest signed distance
from the plane. A strictly negative upper bound excludes any
intersection. A strictly positive lower bound and a negative
terminal position establish intersection by connectedness. Keep
any unresolved sign explicit. A plane intersecting the mouth does
not by itself give a path from the station.

Compare both signs at all positions. For each end with discordant
definite signs, choose just the pair with the largest minimum
certified absolute distance from zero, breaking ties toward smaller
$k$. Check both planes there with the two constructions of the first
study. Verify the opening identity, all route crossings and access
from the station. If no pair qualifies, report the sampled agreement.
Do not extrapolate the interval length, choose a preferred tangent
or define morphology from this exploratory selection. No change of
the frozen main study or catalogue.
