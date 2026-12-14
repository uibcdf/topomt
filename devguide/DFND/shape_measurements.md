# Measuring the shape of a fixed free region

**14 December 2026.** [Step 3](spatial_characterization_itinerary.md#3-describe-a-region-of-interest)
under [Forgejo #179](https://git.uibcdf.org/MolI/topomt/issues/179)
passed on the specified controls. The [BenchLab reader](../../docs/content/benchlab/synthetic/void_with_island/shape.md)
includes the two sections, the offline notebook and all seven archives.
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
- **Void with an island.** The registered 244-facet model at both
  radii has one enclosed component. The [independent topology
  replays](../evidence/reference_validator_geometry_2026_12_14/README.md)
  and original representative agree with strict Python DFND. At
  1.4 and 2.2 Å the integrated volumes are 1468.4938 and 470.6120 Å³.
  The largest principal spread decreases from 3.9803 to 3.8821 Å.
  All three lines meet the sine budget at each fixed input. The
  centroid enclosure is blocked in both runs. Node 0 provides a
  checked free witness in each graph near (−1.9255, 1.3429, 6.6137) Å.
  The equality of these two points is specific to the observations.
  The reference topology alone cannot validate moment integrals.

## Check the union before judging the centroid

A single-box check left `east_2+east_3` and `west_1+west_2`
unresolved. On both models the centroid enclosures straddle the
interior planes at 7.5 and −5 Å. Split the enclosure along each
coordinate at all interior box boundaries. On the interior of a slab
the boxes covering that coordinate stay constant. They include its
endpoints because they are closed. Recurse on the remaining coordinates
with just those boxes. For a zero-width coordinate check the point
itself. A missing slab, however narrow, prevents certification.
Overlap alone or checking just corners does not suffice.

The [additional record](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/shape_seams_v1.json.gz)
binds the two unchanged archives by SHA-256 and records all boxes
and all 40 locations. The replay checks each original graph and free
witness, recomputes shape from each set of saved moments, checks the
whole enclosure against the box union, hull and expanded balls, then
locates its midpoint in the graph. Four results change from unresolved
to free. The other 36 locations match exactly. Negative controls include
a rational gap of $2^{-110}$ nm, a partial overlap and a missing strip.
All twelve assignments on each model remain available.

## Resume here

[Spatial step 3](spatial_characterization_itinerary.md#3-describe-a-region-of-interest)
passes on the registered supports. Next start
[step 4](spatial_characterization_itinerary.md#4-follow-a-corridor)
with supplied endpoints on the four-ring tube. Establish segment clearance
and passage identity before any inference from the graph. Keep the two Y
cuts and automatic chamber boundaries open. No public descriptor changes
follow from this study.

## Reproduction

From the checkout run `python -m devtools.benchlab.shape_study CASE OUTPUT.json.gz`
with one CPU and a 2 GiB address limit. Use separate new output paths.
For the island append the probe option shown below. The initial combined
command reached its 300 CPU-second cap after 302.05 s with 298156 KiB peak
RSS and produced no archive. Separate runs used CPU ceilings of 600 s
for 1.4 Å and 480 s for 2.2 Å. The `seams` command reads the original
tight and wide archives. Running `tight` or `wide` today includes the
union test directly. The [replay tests](../../tests/test_shape_study.py)
bind the compressed inputs,
protocol and checked assignments. Times are single observations on
Ixtlilton in `MolI_dev@3.14`.

| Case | Archive | Wall s | User CPU s | Peak RSS KiB |
| --- | --- | ---: | ---: | ---: |
| paired | [Gates and paired tubes](../../docs/content/benchlab/synthetic/separated_gates/shape_paired_v1.json.gz) | 5.24 | 4.87 | 280172 |
| tight | [Five meshes](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/shape_tight_v1.json.gz) | 140.61 | 138.33 | 193500 |
| wide | [Original mesh](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/shape_wide_v1.json.gz) | 49.09 | 47.93 | 178072 |
| oblate_void | [Two probes](../../docs/content/benchlab/synthetic/oblate_void/shape_oblate_void_v1.json.gz) | 77.81 | 76.68 | 321376 |
| void_with_island --probe 1.4 | [Smaller probe](../../docs/content/benchlab/synthetic/void_with_island/shape_void_with_island_1_4_v1.json.gz) | 247.97 | 241.31 | 294568 |
| void_with_island --probe 2.2 | [Larger probe](../../docs/content/benchlab/synthetic/void_with_island/shape_void_with_island_2_2_v1.json.gz) | 259.99 | 251.09 | 294308 |
| seams | [Support checks](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/shape_seams_v1.json.gz) | 5.52 | 4.84 | 172612 |

Use `python -m devtools.benchlab.plot_island_shape` to redraw the two
vertical sections. Plotting uses floating arithmetic. The archived
centroid and witness checks use the original rational inputs.

On one CPU, 103 tests passed in 102.35 s elapsed with 351164 KiB
peak RSS. These cover shape, moments, section controls, attribution and
the DFN graph. One pre-existing end-to-end `nonresident_passage` test
remains skipped pending a fixture. Its direct classifier test passed.
All 28 documentation and reporting tests passed. The single-worker
strict HTML build used offline extensions from the Conda cache. All
eight downloads and the section figure matched their sources byte
for byte. Running the six code cells using only the downloaded files
reproduced the displayed outputs.
Rust parity for these measurements, full suite, package and platform
qualification remain outside this checkpoint.
