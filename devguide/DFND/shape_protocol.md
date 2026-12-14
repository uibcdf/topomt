# Shape of a specified free region

**Registered controls · 2026-12-14 · [spatial step 3](spatial_characterization_itinerary.md#3-describe-a-region-of-interest) · [#179](https://git.uibcdf.org/MolI/topomt/issues/179)**

Study the uniform distribution of allowed probe centers on a stated
finite support. Use the received frame, nm and the Cartesian origin.
Keep the ten additive [raw integrals](local_moments.md) and their
absolute width budget of $10^{-12}$ in the respective powers of nm.
Add disjoint pieces before normalizing. A zero or unresolved volume
has no reported shape. Preserve the support and every alternative.

## Predictions and decisions

- For the free box with half-lengths $(1,1/2,1/4)$ nm expect centroid
  zero and principal variances $1/3,1/12,1/48$ nm². Split at
  $x=1/4$ nm. Recombine its unequal parts and recover the same
  results, including the contribution of their different centers.
- A prolate box with half-lengths $(1,1/4,1/4)$ nm resolves one
  long line. The oblate box $(1,1,1/4)$ nm resolves only the
  normal to the wide plane. A cube resolves no principal line.
  Include a known tilted covariance and a nearly tied pair whose
  intervals overlap. Report an unoriented line only with separated
  eigenvalue bounds and a verified sine error at most $10^{-6}$.
  Report the resolved complement of a pair when available.
  Require a positive lower bound before dividing by a spread.
- Require centroid and principal spread widths at most $10^{-9}$ nm
  and covariance and variance widths at most $10^{-9}$ nm² on the
  measured cases. Preserve unmet budgets as unresolved. These
  numerical criteria address a fixed input and carry no claim of
  stability to physical perturbations. Test indefinite covariance,
  a flat distribution and a zero volume separately.
- A center can lie in excluded space. Test the entire centroid
  enclosure against the hull, the expanded balls and its intended
  support before claiming membership. Use a checked point in that
  enclosure for component location only after establishing free
  connected clearance throughout the enclosure. Keep a separate
  free witness on each relevant component, with original identity.
  Preserve blocked, outside and unresolved cases.

## Order of transfer

1. Use the three frozen step 2 archives. Compare both halves and
   the whole. The reflection-symmetric six-carbon hull should
   have a blocked centroid even with an open route. Compare
   equivalent tube supports at all six paired settings. Expect
   equal transverse spreads and no individual transverse direction.
2. Use the [staggered chamber](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/cut_membership.md)
   at 0.9375 Å. Retain the original four, qualified subset and all
   twelve complete assignments on both models. Keep the arms as
   well as the chamber. Compare the nine identical physical boxes
   across all five meshes of the tighter model. Require a common
   moment enclosure for each box and match the frozen per-mesh
   assignments, volumes, graph keys and exits. Contrast the
   integrated results with a full-tetrahedron volume-weighted
   barycenter and equal-weight PCA of residence centers on the
   same wet carriers, counting each carrier once. Measure mesh
   dependence separately from moving the boundary. No ranking or
   new acceptance criterion for the chamber windows follows.
3. Bind the flattened void and island PDBs to their existing
   reference profiles at 1.4 and 2.2 Å. At 1.4 Å measure both
   separated pieces of the flattened void and their union.
   At 2.2 Å expect no shape for its empty free set. For the island
   expect one enclosed component at each radius. Test whether the
   centroid is blocked at each radius even though a probe fits
   elsewhere. Retain an admissible witness independently of this
   prediction.

Use one worker. Preserve checks, limits, measurements and inputs.
Stop for discussion on a scientific conflict with independent
geometry. The study has no authority to promote a motif, change
a public descriptor or infer a traversable route.
