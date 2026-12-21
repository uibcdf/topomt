# Compare alternative physical extents on the same capture

For each comparison overlay the candidate planes and retain their separate
sets of blocked patches. Compare the connected pieces reached from the
same landmarks while keeping all unblocked routes. Combine measured
fractions of the common arrangement to obtain intersection, exclusive
volumes and symmetric difference. Compare at each radius separately.
Keep distinct patch selections that recover the same piece. Treat a
distinct extent as an observed ambiguity of the tested selections.
Record missing stations, preserved mouths and any boundary fragments
that separate a piece from another.

- At 2.35 and 2.40 Å in the Y, take every tied minimum-hop frontier
  for each arm of both graph thinning orders. The known junction
  at the origin serves only to select a piece for scoring, after the
  candidate choices are fixed. Compare all candidate pairs within
  each radius, including equal partitions. Retain all opening
  groupings even when a candidate fails to recover a central piece.
- In the two-offset chamber, compare the original axial stations
  and the laterally displaced registered stations in the same
  planes at 0.9375 and 1.328125 Å. Keep a station that is inaccessible
  distinct from a complete physical barrier. Compare the selected
  center at the smaller probe with the frozen central box and at
  the larger probe with the original closed component.
- In the wide blind arm at 0.9375 Å, compare stations on the left
  and middle of the same physical window at y = 1/4 nm. Repeat at
  y = 5/16 nm using the left station and retain the two locations
  as alternatives. Compare the distal volume at both planes with
  independently integrated upper boxes. Repeat the station checks
  in the plugged fixture, with the original distal connectivity
  visible.
- On the two surface depressions, take the verified crossings of
  the northern pass, southern pass and upper bypass as three
  stations on x = 0. Compare their full-plane selections. Keep the
  previous independent reference on the two low apertures separate
  from the full-height opening.

Check topology against certified power cells, with each blocked
subset identified independently in its original plane. Compare
measurements using simultaneous interval overlap with an absolute
width of at most 1e-9 nm³. Run the strict Python and Rust capture
backends on the same SciPy/Qhull substrate. Keep the evidence and
quality decision on the parent, with no new promoted children.
