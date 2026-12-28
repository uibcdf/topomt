# How much of a cut does a measured strip represent?

28 December 2026 · [#178](https://git.uibcdf.org/MolI/topomt/issues/178)

Reserve the comparison before estimating the share of the opening
or the interior. Reuse the [measured strips](index.md#measure-local-depth-and-facing-walls)
from `controls_v1.json.gz`, SHA-256
`8a7b2f13303bf88aec9f000f90b4a79bebc9ba32cd5be64eba31b547a5226b61`.
Keep the exact input coordinates, atomic radii, probe values and
rectangular hulls. Study the wide cut first, then the narrow cut with
the same floor, then the compact well. Use 1.4 and 1.6 Å for all three.

## Predictions

* Each cut has one connected region for the probe center and one
  connected exterior opening. The initial strips leave two ends
  outside their longitudinal span, with positive free area and volume.
* Extend each strip symmetrically only until the distance to either
  end wall is the expanded atomic radius plus the original safety
  margin of 0.001 Å. Recheck the original bounds on continuous depth,
  width and length. Expect a groove candidate on the wide strip, a
  cleft candidate on the narrow one, and insufficient length in the
  compact well even after extension.
* The compact well should gain the most coverage from this procedure.
  Its two horizontal axes are interchangeable. Choosing one as a
  course cannot establish elongation. A high fraction by itself
  must never trigger promotion.

## Measurements and limits

For each span define three disjoint contributions, once on the
free hull opening and again in the volume available to the probe
center. The first is a rectangular core with continuous clearance
from the floor bound to the roof, using the certified lower width.
The second is the remaining free space at the same longitudinal
positions. The third is the free space beyond the two end planes.
Report both ends and test reflection symmetry. Only the first
contribution has the complete rectangular guarantee. The second
can include scallops around atoms. Neither unresolved contribution
inherits the local shape automatically.

Use full coverage of both supports as the test for a claim about
every point. Keep a continuous local characterization even if that
test fails. Report how the two residuals constrain interpretation.
Do not pick a dominance percentage from these development cases.

## Independent checks and replay

Derive connectivity from the complete lattice walls and floor.
Prove the cross sections at the original bounds are connected and
that blocking them separates the interior into three parts, each
incident on the same original opening. Compute independent outward
area and volume bounds from distances to the nearest complete sheets.
Bound each coverage fraction to within a total interval width of
0.002. Refine the integration if necessary. Check the core and both
end witnesses against all atoms with the reference geometry.

Use SciPy/Qhull, strict shared faces, positive-area dry adjacency,
a zero size filter and one worker. Compare Python and Rust on both
graphs, the opening, public results and original ownership. Check
the public total free opening area and center volume against the
independent bounds. On the same captured geometry apply both original
end planes together. Test incidence and volumes against the reference
for the middle and each end. Repeated reads must preserve the source
result. Stop and discuss any scientific disagreement before changing
DFND or its promotion policy.
