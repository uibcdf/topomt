# What can the dry components tell us about a wall?

## Starting observations

Use the [paired lattices](lattice_exposure.md) at 0.4 and 1.4 Å with
the original steric models, strict shared-face queries and one wet
parent per result. A preliminary inspection already found zero and
two dry components at 0.4 Å. The two together occupy less than one
probe volume despite their large spans. Seven of the displaced
parent's 19 nonpermeable boundary faces adjoin dry tetrahedra.
Both large-probe queries have dry components. These are observations
to replay, independent of the following new checks.

## Tests before interpreting size

1. Keep every full-dimensional tetrahedron without a free region.
   Recover dry connectivity from shared faces, check the original
   atom quadruplets and compare both strict backends. Separate wet
   boundary faces touching dry tetrahedra from closed hull faces.
   Keep the original labels and opening identities.
2. Test coverage of each dry tetrahedron independently. Bisect along
   the longest edge until one expanded ball covers all four vertices
   of each piece. Use all atoms as potential blockers. Stop after
   32 levels or 50,000 pieces visited per profile. A budget stop
   leaves coverage unresolved.
3. Compute exact geometric volumes and first and second moments for
   each dry component with uniform volume weight. Compare its volume
   with a probe sphere. Divide the side lengths of a rectangular box
   with matching principal variances by the probe diameter. Check
   three equal-volume controls with different shapes. Equal lengths
   leave the corresponding principal directions undetermined.
4. Test whether each displaced dry tetrahedron at 0.4 Å would have
   zero volume at the corresponding regular sites. Use the same four
   source atoms regardless of the triangulation at those sites.
   Check both probes for increases in the fully dry set on each
   unchanged mesh. Compare the volume represented by dry tetrahedra
   with the inaccessible volume from the independent hull geometry
   and the earlier free-volume measurement.

The small displaced components may be extensive along one or two
directions. Relate that result to the measured exits. A wall that
constrains passage requires additional evidence of separation or
lateral enclosure. This study sets no shape thresholds and changes
no public family or mouth policy.
