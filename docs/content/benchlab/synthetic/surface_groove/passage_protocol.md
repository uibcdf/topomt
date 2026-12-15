# Can a probe go around an obstacle and still be confined?

## Fixed controls

Use the original [groove](index.md) and [narrow tube](../straight_tube_narrow_dense/index.md)
at 1.4 Å. Repeat at 2.2 Å on the groove and 1.2 Å on the tube. Retain
the [opening survey](opening_shape.md) inputs and the [seven
stations](../local_exits_and_walls.md) from −4.5 to +4.5 Å with
1 Å of axial padding and a 6 Å transverse range. Use the coordinates
and radii received by each public query. Check the original tube
path on both the stored reference and the reader's model.

The previous study establishes a lateral barrier on the tube hull
and upward escape along the groove. It leaves open where a barrier
lies inside the hull and what the dry components alone establish.

## Grouping the same dry nodes

- Keep every full-dimensional tetrahedron without a free region.
  Two dry tetrahedra sharing a face are neighbors in the primary
  graph. Include isolated nodes. Compare the connected components
  with the native face policy. Separately admit shared edges and
  compare with the native edge policy. Record all new pairs and
  mergers, including the case of no change. Sharing just one atom
  is insufficient in this study.
- Predict the same dry support, wet regions, openings and physical
  obstruction under both grouping rules. Keep the original public
  result. Measure fully dry volume and the principal dimensions of
  each group as in the [lattices](../pathological_jittered_cube/dry_banks.md).
  Check coverage by expanded atoms within the previous budget of 32
  bisection levels and 50,000 visited pieces per query. A budget stop
  leaves that certificate unresolved.
- Compare these supports with the connected groups of expanded balls,
  the entire excluded volume and the first atoms struck along the
  original 84 transverse rays. Test how often any first contact atom
  is a vertex of a dry tetrahedron. Keep ties. A shared source atom
  gives provenance. The actual contact can lie on another part of it.

## Separate a detour from a lateral exit

1. Between every pair of the seven stations, test the straight chord
   against all atoms and verify the intervening reference path. The
   groove path is the line at `y = 0`, `z = 5.5 Å`. Retain blockers
   and the actual endpoints. A blocked chord plus a free connecting
   path proves a detour. Check the nominal tube axis separately.
   There is no assumed number of blocked chords.
2. Within the common padded interval (−5.5 to +5.5 Å), seek a
   continuous barrier on the four long sides of a square prism of
   half-width 2 Å around the tube's nominal z axis. Require strict
   containment in the actual hull and the verified path inside the
   prism. Tile each side with triangles. Prove each piece covered
   by one expanded atom, subdividing up to eight levels. Repeat
   using only atoms belonging to dry tetrahedra. An uncovered sample
   disproves coverage of that particular surface by that set. A
   budget stop is inconclusive. Neither result alone proves an exit.
3. Over the same axial interval and within the same 2 Å half-width
   about the groove line, test free upward motion from 5.5 Å to the
   true upper hull plane. Check symmetric half-widths 2, 1, 0.5
   and 0.25 Å, reporting the widest certified candidate. Predict
   a continuous strip in the groove and four covered sides for the
   tube with all atoms. Retain the previous direct-exit and whole-hull
   checks independently of this test.

These comparisons apply only to the indicated paths, spatial supports
and probe radii. No family change or universal dimension cutoff follows.
