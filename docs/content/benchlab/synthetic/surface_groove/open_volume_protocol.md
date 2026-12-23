# Protocol for following the open volume

Use the original atom-center hulls, carbon sites, radii and index order from
the frozen `surface_groove` and `blind_well_d6_r6` reference receipts. Fix
the parent at the received 1.4 Å cut by its registered midpoint or axial
anchor, respectively. Measure at 1.4, 1.8 and 2.2 Å. The middle cut uses
the received binary64 value of `0.18 nm`. The two endpoints use the exact
numbers in the original receipts.

Request the public center-volume balance and follow the selected component
by spatial inclusion with strict contact exclusion. Use SciPy/Qhull,
`shared_faces`, positive-area dry adjacency, and one worker per cut.
Keep endpoint identifiers scoped to their respective captures.

Recheck full atomic power topology and component volumes for every cut,
with absolute enclosure width at most 10⁻⁹ nm³ for the reference volumes.
Every larger-probe component witness must give the same original owner in
DFND and the independent model. Every larger-probe opening representative
must point to its own boundary patch at the larger radius and to its
reported ancestor on the boundary at the smaller radius.

Express open, enclosed and lost-fit volumes as fractions of the original
selected parent. Replay the exact no-trapping cover from the original radius.
An interior or opening split seen at two cuts gives an interval for the
observed separation. Other intermediate branches can occur within that
interval. This experiment supplies evidence for wet-family interpretation.
