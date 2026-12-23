# Protocol for open-depression depth

Use the original catalogue PDBs for the shallow bowl, the deep bowl
and the surface groove. The bowls were carved with the same nominal
sphere radius of 9 Å and depths of 2 and 6 Å. Their finite slabs
and atom grids differ. The groove is an elongated contrast.
Use their received argon model at probe radii of 1.4 and 2.2 Å.

At each of the following positions in the x–y plane, find the upper
intersection of the vertical line and the closed atomic-center hull:

- The construction origin `(0, 0)`.
- Both ways along each axis at 3 and 6 Å from the origin.
- The four combinations of ±3 Å in x and y.

Measure from the upper intersection along −z to the first expanded-atom
contact or lower hull. An excluded upper endpoint gives zero entrance
depth on that line. Preserve the event type even when two distances
coincide. Check contact with every atom and keep all tied source atoms.
Use exact signs for membership and outward bounds of at most 2⁻⁶⁴ nm
for a wall distance. A positive interval from the roof is an explicit
straight path in both directions.

Locate every roof point and a point halfway down every positive path
in strict DFND. Require the interior point and the roof to share the
reported parent and physical opening. Report the public feature and
mouth IDs at the stated probe. Verify both strict backends on the same
SciPy/Qhull mesh. Keep the directed measurement tied to the supplied
construction axes.

At the central column's halfway point, trace the first event in each
Cartesian lateral direction. Report the sum of the opposing distances
along x and along y, retaining the stopping events separately. The
column depth and these two spans describe a sampled part of the parent.
They do not measure its deepest point or complete width. A blocked roof
position gives no verdict on access along a bent path or fit below it.

Check whether the depth contrast of the bowls survives the atomistic
receiving and whether the groove instead shows a longer lateral span
in its construction direction. Keep the existing public family labels.

## Follow-up for a mouth missed by all registered lines

The initial shallow-bowl run at 2.2 Å found no entrance on the 13
lines and still reported a mouth. For any registered opening with no
match on the fixed lines, test the representatives of its free hull
patches that lie on the upper hull. Verify each positive vertical
segment against the original atom model and its parent in DFND. Keep
the longest lower-bound depth among those representatives. Record
this check separately from the fixed sampling pattern.
