# Distances, first exits and equilibrium weight in the Y

Fix the 2.4 Å probe, the 88 source atoms and the verified closed hull of
their centers. Use the original finite strict graph and the equal-patch walk
from the preceding studies. The original energy comparison here concerns an
ideal hard probe at configurational equilibrium, uniform over all allowed
center positions in the hull.

- Bind the graph to SHA-256
  `b2f5265f18f8fd9964820b4b8535b9f6a6d7e12ace0f5da73d4b4570d838f23b`
  and the walk to
  `6a8efae6e53f71c8629f61ec6b43a8a77ac3d6cf5dc87174d5ad80c741d95307`.
  Verify the physical model against both. Each of the 85 wet carriers has
  a single connected local region. Refuse to assign the full accessible
  volume of a shared carrier to either region.
- Partition the complete hull by all probe-expanded atomic power cells.
  Measure their free volume by the outward analytic edge integrals. Clip
  those same cells to each wet tetrahedron and integrate each local volume.
  Verify geometric partition volumes exactly, disjoint tetrahedral interiors,
  positive local free volumes and agreement of their sum with the whole-hull
  integral performed without those tetrahedra. Allow 128, 256 and 512 dyadic
  bits for an edge primitive. Retain rational bounds. The complete volume
  comparison must resolve to 1e-6 Å³ or better.
- Record the three per-mouth hop counts (zero on each mouth's incident
  regions), the probabilities of first crossing each named mouth and the
  accessible volumes for the fine regions. On a depth group retain its
  membership, per-mouth distance ranges, probabilities of the grouped walk,
  the ranges of original probabilities and the sum of its members' volumes.
- Project the equilibrium weight and the original jump-visit fractions onto
  four discrete coordinates: distance to the nearest opening and distance
  to each of the three named openings. Each bin is one hop wide. Give the
  relative configurational energy in units of kBT as ln(V_0/V_k), relative
  to that field's depth-zero bin. Record separately the negative log visit
  ratios for matched injection and for entry through each mouth. Compare
  the grouped walk on the nearest-opening layers shared by all its members.
  Retain an unbounded or undefined value if a ratio lacks positive support.
- Compare the pre-existing origin region (20) and the region of maximum
  first-exit entropy (50). The physical volume controls are a known empty
  simplex minus a spherical octant and the same simplex split in half.
  Disjoint bins and alternate groupings must conserve total volume. A
  projected maximum on a graph coordinate alone does not qualify a kinetic
  barrier, reaction path, junction position or physical escape time.
