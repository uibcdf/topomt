# Can the bend method follow a helix or take a shortcut?

This is a transfer control for the [bend](../two_chamber_tube/opening_points.md).
The [earlier observations](index.md) are known. Freeze the selection
before constructing routes. Use the original 384 argon centers, uniform
1.88 Å atomic radius, received binary64 nm, strict atom clearance and
the complete closed center hull. No ocean shortcuts.

- PDB SHA-256 `4d74ca0c668dc7f1027d870cc11b6756fcb814b9dfa8a71b538114e097666a02`
- Reference SHA-256 `bd0417115ec031f4e6e1797c6ee5474fd0d44a1655d5c8878eaf404735ba1ec9`

## Predictions and endpoints

1. At 1.4 Å expect a single two-mouth component. Seek a short passage
   that skips a turn and a wider route following the coil. A short
   path may approach the z axis where angular measurements are fragile.
2. At 2.2 Å expect the original upper opening to split. Keep only
   the two terminals belonging to the channel. Preserve the other
   pocket and the enclosed void. Expect a winding passage, even though
   nine segments of the nominal spine fail. Test whether the wider
   path at 1.4 Å still works.
3. Compare the full groups of supporting hull planes with the
   independent receipt, including the other regions. Require the
   public families and native incidence to agree. Discuss a conflict
   before changing DFND or promotion.

Orient from lower to higher z. On each mouth choose an attaining
point of its largest verified face bound as on the bend, breaking
exact ties lexicographically. Keep all candidates. Abstain if a
bound is unresolved. Keep these ends fixed between automatic objectives.
After selection repeat the comparison using the two supplied hull
points as a separate control. Keep all supplied interiors out of
the search. Replay the supplied nominal spine, straight chord and
certified end route at both radii.

## Route evidence

Bound capacity by the weaker opening and the separating face cut
on the complete tetrahedral mesh. Check a lower witness with paths
through empty sphere centers in the hull, using adjacency and visible
straight connections to the endpoints. Keep an unrestricted widest
candidate and a length-oriented candidate at the query probe. Favor
shorter travel when capacities tie. Test direct shortcuts on the
chosen paths, retaining the unshortened curves. A failed proposal
or an unclosed bound remains visible. Claim a best minimum only if
the physical witness meets a verified upper bound exactly. Lengths
give upper bounds on shortest travel.

Count signed crossings of the positive x ray in xy with half-open
endpoints. Record net turns including the endpoint angle difference,
minimum projected distance to the axis and any axis hit. A hit leaves
winding undefined. At fixed endpoints compare integer crossing
counts and seek alternatives with one or two additional or missing
turns. Limit the search to partial counts from −3 to +3. Reject
routes that repeat a station to manufacture a loop. This is a
projection descriptor. The axis is not a declared obstacle.

For reported paths verify the full segments against all atoms,
hull containment, terminal ownership, length, tortuosity, minimum
available radius and limiting atoms. Trace the winning automatic
routes on the strict DFN and check reversal. Use the larger probe
as a cross-check on the smaller query. Distinguish a path through
the hull from a prescribed winding and both from a public feature.

## Work budget

Use one idle-priority CPU with native thread pools limited to one,
2 GiB address space and up to 300 CPU seconds per bounded stage.
Use a small pilot first. Limit the hull extension to explicit
triangular checks with up to 384 centers and 244 facets. Leave
general and topology defaults unchanged. Reuse the original
independent partition and recompute the route checks. Keep partial
results on budget exhaustion.
