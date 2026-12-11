# Which side owns a tetrahedron after a split?

Use the [six-carbon gates](index.md) to test transfer of wet regions.
The initial system at 1.0 Å has a single exterior opening. This is a
lineage experiment on the finite graph, outside the two-mouth search.

Keep all atoms in the packaged PDB, frame zero, MolSysMT van der Waals
radii, the strict Python query and a single mesh. Register three cuts at
1.0, 1.38 and 1.4 Å. Use all wet regions and preserve the identifiers of
each query. The [earlier test](https://git.uibcdf.org/MolI/topomt/src/commit/ab90e13faf7c3c6f4798566588b22e870554d4fc/tests/test_chamber_lineage.py)
checks parent multiplicities. Here check the identity of each parent,
the ambiguity of each side assignment and the crossings incident on it.

## Predictions

Compute all three inclusions using a surviving witness in the same
tetrahedron. A parent with no descendants is extinct at the new probe.
A parent with descendants reaching distinct finite components belongs
to the transition and has no unique side. Multiple descendants reaching
one component give a single owner. Separate direct crossings between
distinct owners from those incident on a transition or an extinction.
Keep each original adjacency with its multiplicity.

- From 1.0 to 1.4 Å, expect A and C to have distinct unique owners.
  Each of B and D should have descendants on both sides. Retain the two
  possible passages through B and D. Neither whole tetrahedron can be
  assigned to one side.
- From 1.38 to 1.4 Å, expect two distinguishable wet regions in each of B
  and D, each surviving on its own side. Test direct inclusion against
  composition through 1.38 Å.
- As a separate loss control reuse the late [moving throat](../two_chamber_tube/moving_throat.md)
  at 0.215 and 0.220 nm. Recover the original extinct carrier, surviving
  sides and crossings. Compare after translating region IDs to the
  original carrier numbering.

## Reference

Check every local wet witness with the independent all-atom topology of
its own tetrahedron, including at the smaller probes. Check the whole
hull separately. Reject a wrong parent even if the component counts and
the four supporting atoms match. Test that a deliberate interchange of
two parents within one carrier fails. Preserve unsupported states instead
of forcing a cut. Keep the public catalogue unchanged.
