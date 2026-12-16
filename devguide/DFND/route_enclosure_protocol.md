# Can a strict DFN recover the enclosed parts of a route?

**Pre-run plan for [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**
Use the [fixed prism series](square_window_passage.md) at revision
`2836e70`. This developer experiment concerns one straight route through
a right prism and a single connected free interior. A section permits
escape when the probe center on the route can reach a lateral hull
opening without changing axial position. Exclude both terminal planes.

## Information available to the estimator

Use the complete received steric model and strict DFN with its opening
and patch ownership. Withhold the layer table, reference axis, gap
indices, closed length, side thresholds and public family. Choose the
unique longest straight chord normal to opposing parallel end planes
between unique attained opening-clearance maxima. Check strict clearance
against every expanded atom. Require perpendicular sides, reject
ambiguous axes and preserve opening IDs. These choices are specific to
the experiment. There is no automatic assignment for a bent route.

## Two independent implications

1. Bound where each lateral opening projects onto the axis, using the
   actual free pieces on its carrier triangles. Outside their union
   the section has no lateral exit, including along a curved path.
2. Sweep transverse straight segments to side planes along the axis.
   Subtract all axial positions where any expanded atom intersects a
   segment. A clear segment witnesses escape throughout that interval.
   Register the receiving opening at an interior point and retain the
   continuous interval with that opening. Compare side normals alone
   with the addition of directions to the prism corners.

Treat uncovered differences as unresolved. Measure lengths using unions
of intervals, keeping separate opening IDs on overlaps. An interval
endpoint is a limiting position. Test point contact separately when
claiming strict fit. Report lengths from both ends and total enclosed
length. No inference about motion probabilities or family promotion.

## Acceptance and additional controls

Freeze this plan before running the estimator. Compare all nine variants
to the [independent geometric prediction and validator](../../docs/content/benchlab/synthetic/square_window_passage/protocol.md).
Require overlap with the reference length intervals and at most
$10^{-10}$ Å uncertainty in each length. Check every retained lateral
opening and test the midpoint independently of the total. Use both
strict DFND backends and one worker. Compare Python and Rust clipping
on the same mesh. The profile calculation itself runs in Python.

Use two separate controls built from the same frozen coordinate table
and verify the complete region and opening inventory before profiling.

- Keep layers 0, 3, 4 and 8. Two gaps longer than twice the expanded
  radius give separate lateral openings. The two central rows form a
  closed bridge of length $b+2h$, where $b$ and $h$ have the definitions
  in the original protocol. Expect three enclosed stretches and four
  openings including both ends. Taking the span of all exits together
  would erase the bridge.
- Keep only layers 0 and 8. Add four spheres of radius 0.1 Å on the
  middle plane at transverse coordinates $(\pm0.875,0)$ and
  $(0,\pm0.875)$ Å. Preserve the 0.4 Å probe. All four normal segments
  are blocked over 1 Å. A diagonal misses the added obstacles by more
  than the expanded radius, since $0.875/\sqrt2>0.5$ Å. Expect an
  unresolved middle with normals alone. Adding the corners should
  recover the original exposed interval. Keep this mixed-radius check
  separate from the nine profiles.

Report disagreements before changing DFND, the validator or the public
catalogue. The matched examples are a test of the measurement on
specified geometry. They cannot define a universal channel threshold.
