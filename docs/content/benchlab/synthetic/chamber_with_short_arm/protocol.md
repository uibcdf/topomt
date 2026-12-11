# Section-area intervals and the terminal arm segment

Use the moved, separated, adjacent and shifted-plane chambers as controls.
Reserve two new geometries. Shorten the long east arm by placing its
mouth at 3.75 Å, only 1.25 Å past the first window. In a second model,
enlarge the four cardinal wall atoms in successive outer east planes.
Keep the first east window at 2.5 Å in both cases. Check the all-atom
hull, the central box and its four windows at a 0.9375 Å probe.

Use the refined east minima from the three registered station grids.
For a retained axial interval, project each expanded atom to the same
transverse square using its nearest axial approach to that interval.
The union of those larger disks gives a lower bound on free area at
every axial position. Its farthest approach gives smaller disks and
an upper bound on free area. Bound both areas by rational subdivision.
Combine the bounds over the retained intervals without assigning an
area to a midpoint. Use the same square and open probe as the scan.

## Arm reference and decision

Start the terminal segment at the later of two axial positions. One
is one lattice spacing before the hull. The other is the upper end of
the last observed east constriction interval. Divide the segment into
two equal lengths. Check the free volume of each half with the
independent volume verifier. Use these volumes to bound the mean
free area of the segment and of its two halves. No reference position
is used to choose the segment.

Label a segment stable at this scale when the absolute difference of
the two half means is bounded by one tenth of its mean area. Label it
narrowing or widening if the signed difference is strictly larger than
that magnitude. Preserve overlap of the comparison intervals as
unresolved. The tenth is a registered test tolerance for this fixture
family. Record actual segment length when it falls below one spacing.

For a stable segment, compare each minimum's area bounds in order with
the mean area. Skip a section certainly wider than the mean. Return
the first section whose upper bound is at most the lower mean bound.
Withhold selection when the comparison overlaps or the arm lacks a
stable reference. Also record the section selected without the
stability requirement to expose false confident choices.

Keep the reserved physical and native checks separate from these
choices. The two halves test area change at the declared length and
probe. They do not certify a uniform or monotone arm at every position.
