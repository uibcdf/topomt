# Local refinement of sampled clearance minima

Start from the saved scans of the separated and adjacent necks. Each
strict minimum and each pair of overlapping low samples starts a
separate search between its two higher flanking stations. Keep the
aligned, quarter-step and half-step grids. Use the same square sleeve
and the same maximum fitting probe radius at each station.

A sample that rejects a probe supplies an upper bound on the minimum
clearance over the search interval. To exclude a subinterval, project
each expanded atom onto the square using its closest axial approach to
that subinterval. If the complement of the resulting disks contains a
strictly free point at the current upper bound, that same lateral point
admits the probe throughout the subinterval. Exclude the subinterval.
Otherwise retain it. Bisect the retained intervals and test their
midpoints for improved upper bounds. Store all retained intervals when
the enclosure is at most 0.0390625 Å wide or after eight subdivisions.
The resulting enclosure contains every minimizer within the original
flanks. It makes no claim about minima outside them.

Re-run the three grids on the shifted-plane case. In that case the
first east atomic plane moves outward by 0.234375 Å. Its expected
constriction remains the first east plane, now at 2.734375 Å. Keep the
same spacing, positive probe and sleeve. Score the position brackets
against an independent physical reference. At each tested neck use
exact tile coverage of the sleeve at contact, and use the axial line
to establish larger clearance on either side within its flanks. The
shifted geometry also receives an independent chamber and hull check
at the open probe.

This experiment locates constrictions. The choice of which constriction
delimits a chamber remains a separate test against the moved and
adjacent controls.
