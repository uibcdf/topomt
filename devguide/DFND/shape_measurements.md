# Measuring the shape of a fixed free region

**Partial checkpoint, 14 December 2026.** [Step 3](spatial_characterization_itinerary.md#3-describe-a-region-of-interest)
under [Forgejo #179](https://git.uibcdf.org/MolI/topomt/issues/179)
paused for the [reference review](reference_validator_review_2026_12_14.md).
The [registered protocol](shape_protocol.md) predates these measurements.
All results here are development evidence. No public descriptor, feature
assignment or preferred chamber window changed.

## From additive integrals to a direction

Sum the [ten signed moments](local_moments.md) before dividing by the
positive volume. The centered second moment per volume includes the
separation of the pieces. NumPy proposes directions at the midpoint of the
interval matrix. The [calculation](../../devtools/benchlab/shape_bounds.py)
constructs an exactly orthogonal frame by taking cross products of integer
vectors. Project the interval covariance onto the normalized frame. Let
$d_i$ be diagonal midpoints and $e$ the maximum absolute row sum of the
interval residual from that diagonal. Symmetry bounds the spectral error
by $e$. Each ordered eigenvalue lies within $e$ of its ordered midpoint
by Weyl's inequality. Intersect with the nonnegative domain of a covariance
and take outward square roots.

For an isolated line let $g$ be its smallest separation from the other
diagonal midpoints. Projection onto the other true eigenvectors bounds the
sine error by the candidate's residual norm divided by $g-e$. Use the
absolute residual row sum as its numerator bound. Require $g>2e$, disjoint
reported eigenvalue bounds and the registered sine budget. A repeated pair
can have a resolved normal. Analytic unequal splits, flat, tilted, nearly
tied, symmetric and inadmissible inputs exercise these distinctions.
This uncertainty pertains to arithmetic at fixed input.

## What has been checked

- **Gates and tubes.** Rebuilt all 14 strict Python graphs, read the
  signed moments and checked free witnesses in the intended regions.
  The whole six-carbon centroid is blocked at both probes. Its two
  half-centroids are free and change from one common component to two
  distinct components. The tube pairs agree on all six settings and
  three supports. Only the long principal line is resolved.
- **Staggered chamber at 0.9375 Å.** All ten bounds for each of nine
  physical boxes intersect across five meshes and the direct box
  integral for the tighter model. Whole carriers contribute once even
  when split between wet nodes in one box. The other model has one
  mesh. Both retain the four original cuts, the qualified subset
  (four tight, two wide) and all twelve joint assignments, including
  their arms. The twenty distinct supports per model are stored once.
  On the tighter central box the integrated principal spreads are
  approximately 0.9510, 0.8779 and 0.6059 Å. The largest unweighted
  residence-center spread ranges from 0.9303 to 1.3075 Å on those
  same meshes. The full-carrier barycenter y coordinate varies from
  0.1858 to 0.2632 Å. The integrated y coordinate is 0.1367 Å.
  The two comparators use all distinct wet carriers in the selection.
  Moving the cut across twelve assignments instead gives largest
  integrated spreads from 0.9510 to 2.2839 Å. Each assignment has its
  own physical support. These comparisons confer no window ranking.
- **Flattened void.** At 1.4 Å the public result contains two voids.
  Matching independent representatives identify both components.
  Their volumes are about 3.3104 and 0.6836 Å³. Both individual
  centroids admit a probe. Their union's centroid is blocked. At 2.2 Å
  the free set is empty, the dry graph remains and no shape is returned.

## Resume here

1. Run `shape_study` on `void_with_island` at both registered probe
   radii. Its 244 triangular facets now pass the [bounded incidence
   proof](reference_validator_exact_geometry.md#the-triangular-case).
   The [two topology replays](../evidence/reference_validator_geometry_2026_12_14/README.md)
   preserve the registered model identities. The standard 192-plane
   limit remains in force elsewhere. Check the centroid, free witnesses
   and directions before accepting an island shape archive.
2. The centroid enclosures of `east_2+east_3` and `west_1+west_2`
   straddle the internal x planes at 7.5 and −5 Å on both models.
   The single-box inclusion test conservatively returns `unresolved`.
   Check exact coverage by the selected union, with a gap and a partial
   overlap as negative controls. Keep the separate free witnesses.
3. After those checks, prepare the BenchLab reader and offline replay,
   then reassess the step. Stop for discussion on any scientific
   conflict with independent geometry. Keep both Y cuts open.

## Reproduction

From the checkout run `python -m devtools.benchlab.shape_study CASE OUTPUT.json.gz`
once per row under a single CPU and a 2 GiB address limit. The
[replay tests](../../tests/test_shape_study.py) bind the compressed inputs,
protocol and checked assignments. Times are single observations on
Ixtlilton in `MolI_dev@3.14`.

| Case | Archive | Wall s | User CPU s | Peak RSS KiB |
| --- | --- | ---: | ---: | ---: |
| paired | [Gates and paired tubes](../../docs/content/benchlab/synthetic/separated_gates/shape_paired_v1.json.gz) | 5.24 | 4.87 | 280172 |
| tight | [Five meshes](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/shape_tight_v1.json.gz) | 140.61 | 138.33 | 193500 |
| wide | [Original mesh](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/shape_wide_v1.json.gz) | 49.09 | 47.93 | 178072 |
| oblate_void | [Two probes](../../docs/content/benchlab/synthetic/oblate_void/shape_oblate_void_v1.json.gz) | 77.81 | 76.68 | 321376 |

The two shape modules' test files, attribution tests and selected dry graph
and gate regressions passed together (47 tests). The public reader, Rust
parity for these measurements, full suite, package and platform qualification
remain outside this checkpoint.
