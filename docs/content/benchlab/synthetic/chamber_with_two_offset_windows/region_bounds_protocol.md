# Bound recovery with split tetrahedra at the box boundary

The frozen transfer can be compared with the chamber box by bounding
how much of each split tetrahedron lies on each side. Retain the
original volume receipt that withholds scores for partially selected
carriers. Keep every selection and probe radius fixed.

Where a carrier has several local regions and crosses the box, ask
the independent verifier to enumerate those regions in the whole
tetrahedron and verify their individual volumes. Assign regions by
the native free witnesses, checking that every independent region
has one owner and that the whole volume reconciles with the carrier
partition. Independently match the full-hull components and the one
central component before using zero interior volume for other
components.

For a region with total volume T, its inside volume lies between
the maximum of zero, T lower minus carrier outside upper, and carrier
inside lower minus the upper total of the other inside-eligible
regions, and the minimum of T upper and carrier inside upper.
Obtain the outside bound by exchanging inside and outside and
including all other regions in the outside constraint. Reconcile
the resulting enclosing intervals with the independent box volume.
Use these bounds to report the baseline error and the whole-region
minimum. Flag choices whose costs overlap and report connectedness
separately. These intervals can be wider than independently measured
individual volumes. The bounds do not impose an extra vote or use
the box to alter the frozen candidate.
