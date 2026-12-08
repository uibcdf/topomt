# Which uphill regions account for the missing routes?

Hold α and its original hop distances fixed. Compare the union of the exact
downhill supports from β and γ with **all** regions reachable uphill from α
in the original graph. Use the patch multiplicities, absorbing crossing law and
seed 20261209 of the eastern experiments. The ocean can be crossed at β or γ.
Run 10,000 original uphill walks. At entry into a closed level group, its
ultimate fate is known and its trajectory can end.

Classify a closed equal-depth group with no ascending successor and no exit
patch as a trap. A region outside all such groups may still be forced to enter
one, may have both successful and trapped continuations, or may reach only
exits. Report these separately. Solve absorption probabilities with rational
patch counts on each level group, including the choice of β or γ. Check them
against reverse reachability and one-step probability conservation at every
region. Compare the possible and sampled first transitions into certain
failure, including the region containing the origin and the previously
identified junction candidate. Interpret trapping relative to this directed
rule on a physically connected, fixed-radius channel.

As an orientation control, repeat the original uphill experiment with β
and γ as entrances. Recompute the hop field for each entrance on the same
85 regions. Use seed 20261208 plus the entry ID and 10,000 walkers per
entry. Compare each viable support with its independently saved directed
destination sets. Intersect the forced-failure supports and the closed
groups across orientations and inspect the known choice at 55.
For each forced-failure region find one path on the full graph to either
remote outlet minimizing the number of steps back towards the entrance.
Break ties by the number of level steps and then path length. Save a
region-by-region witness for this measure of the cost of escaping a trap.
