# Dry adjacency and local escape in the tube and groove

**15 December 2026, [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The [protocol](../../docs/content/benchlab/synthetic/surface_groove/passage_protocol.md)
in `0b6a3d3` compares face with edge adjacency and asks separately
about detours and enclosure.

## Additional geometric check prompted by the grouping result

The primary comparison found nine dry components in the groove by
face and one by edge at both radii. At 1.4 Å, 386 additional pairs
span different face components. This suggests a test for a possible
triangulation effect before interpreting line contact as a wall.
Keep the two native policies unchanged. On the same full-dimensional
cells use the existing common subdivision for coplanar faces of
opposite orientation. Link dry cells across a seam only if the
intersection has positive area. Compare these groups with both native
partitions. Check two pyramids with matched and crossed diagonals and
retain the individual contact triangles and their overlap polygons.
This diagnostic can distinguish a missing common triangle from true
edge-only contact. It cannot establish lateral confinement.
