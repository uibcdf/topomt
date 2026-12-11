# Adjacent necks and shifted sampling stations

Move the four enlarged cardinal atoms that define the distal east neck
in the [serial-neck geometry](../chamber_with_serial_necks/index.md) from
the third lattice plane to the second by exchanging radii with the four
atoms at the second plane. Preserve coordinates and source IDs. The first
east plane still delimits the chamber. A tighter east constriction now
immediately follows it. This is a challenge to the calibrated area rule.

Replay the original rule in the [area study](../chamber_with_asymmetric_necks/protocol.md),
including its factor of two and single-section requirements. Use its
0.9375 Å probe, square sleeves and 0.3125 Å station spacing. Keep the index
range fixed on each arm. Shift the station coordinates by zero, one
quarter and one half of a station step, with positive shifts pointing
outward. Apply all three grids to the adjacent-neck case and the original
serial-neck control. The geometry and its probe stay fixed across grids.

Keep the first strict sampled radius minimum and the area rule as two
separate results. For each returned station, record its signed error
against the registered plane. Count locations within half a station step
as recovered at sampling resolution. Larger errors and unresolved results
remain separate. For diagnosis, also record any pair of neighboring samples
whose radius intervals overlap and whose upper bounds both lie below both
flanking lower bounds. Use these pairs only to explain why a minimum can
be absent from the strict rule. Do not use them to change either selection.

Independently check the center-to-mouth paths and the hull and central box
topologies at 0.9375 Å. At 1.171875 Å, certify a path from the center to the
first east window and certify coverage of the entire second east plane.
Check the exact threshold at the two neck planes with the axial center
point and a separate rational tile coverage proof. Score the selection of
whole regions using the verified central box to distinguish an error in
locating the plane from a limit of the DFN representation.
