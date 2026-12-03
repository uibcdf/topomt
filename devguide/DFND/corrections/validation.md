# How to verify the DFND correction

The question at each probe is whether two **specified free positions** can
reach each other inside the declared support. Equal region counts can hide
an incorrect assignment of exits. Check both the partition of free face
patches within each tetrahedron and the paths obtained by joining neighbors.
The [checkpoint](README.md) defines the model and intended graph.

## Resume with two distinct failures

The pilot samples the centroid and the interior sixteenths of each edge for
free witnesses. Its exact reference separately labels free positions in the
whole tetrahedron. The signs of those reference positions against the saved
cuts distinguish two reasons for missing a split.

| Start here | What the catalog already establishes | Next experiment and passing observation |
| --- | --- | --- |
| `holdout_001`, 1.8 Å | The cut from atoms 1 and 2 puts the two reference regions on opposite sides. The sampler reaches one side. Face 1–3–4 has a free patch in each region. | Construct witnesses from the free face patches using the input spheres. Check their strict all-atom clearance and opposite signs independently of the reference labels. Then repeat on `holdout_085`, `holdout_096` and `holdout_098`, which also have cuts that distinguish their regions. |
| `holdout_023`, 1.0 Å | The reference has two regions. The pilot produces **zero covered cuts**. More samples against those same cuts have no way to distinguish the two regions. | Trace the exact visible-face calculation, recover both region-to-patch assignments, and exercise the fallback in the proposed classifier. Evaluate any new separator against this result. |

Two further cases, `holdout_014` and `holdout_099`, each have one free
region and zero sampled witnesses. Retain them as controls against declaring
a tetrahedron empty. The [catalog queries](pilot.md) recover the inputs,
region representatives, cuts and face patches for all seven cases.
Once examined during development, these 100 profiles are regression data.
Use a fresh independently generated cohort to assess revised filters.

## Local acceptance

1. Read the same source coordinates, atomic radii, probe, obstacle set and
   strict-contact convention in both calculations. Keep native local capacity
   and tolerance fields available as diagnostics. Include a case in which an
   additional atom changes the power-center decision.
2. For each nondegenerate tetrahedron return the complete region count, the
   partition of each face into free patches and the owning region of each
   patch. Retain the incidence of each free edge interval with the adjacent
   face patches. Compare partitions by physical membership, allowing arbitrary
   ordering or renaming of region IDs. Preserve enclosed regions with zero exits.
3. Give every proposed separation a covered cut and strict free witnesses, or
   an exact component proof. A filter may return *unresolved*. Run the exact
   route for that case before returning a complete answer. Verify the full
   output against the independent checked 3D reference on all 183 profiles.
4. Check atom relabeling, permutation of tetrahedron vertices, rigid motions,
   heterogeneous radii and near-tangent closures. Bracket B's irrational
   threshold with exact inputs and use its analytic contact result for
   equality. Keep exactly flat mesh rows identifiable as lower-dimensional
   geometry when assembling neighboring cells.

## Acceptance on assembled systems

| Control | Required physical observation |
| --- | --- |
| [Six-carbon separated gates](../../../docs/content/benchlab/synthetic/separated_gates/index.md) | At 1.0 Å the AB and BC gate points connect inside B. At 1.4 Å B and D each split, A and C each have one region, and AB and BC are in different regions of B. The finite hull has two free regions. Check the six face-patch incidences of B explicitly. |
| [16-carbon parallel passages](../../../docs/content/benchlab/synthetic/parallel_passages/index.md) | At 1.0 Å all 28 solid tetrahedra have one region and the finite hull has one. At 1.4 Å 14 tetrahedra split. Recover two separate longitudinal paths and two hull regions. Check shared-patch correspondence across the repeats and account for the three exactly flat rows. |
| [Regular tetrahedron](../../../docs/content/benchlab/synthetic/regular_tetrahedron/index.md) | At 1.2 Å four face patches connect through one interior region even though every edge is blocked. At 1.4 Å one region survives with no free face. At 1.7 Å the tetrahedron is empty. |
| [Isolated controls](../../../docs/content/benchlab/synthetic/isolated_tetrahedron_connectivity.md) | At 1.4 Å B and Detour share the same six edge interval counts and have two and one regions respectively. Recover the off-center cut in `offset_B` and all six regions in `six_regions` for both radius assignments. Six is an observed count. |
| [Narrow straight tube](../../../docs/content/benchlab/synthetic/tube_reference_comparison.md) | At 1.4 Å, 402 of 445 tetrahedra are empty and all 43 habitable tetrahedra are connected. Preserve the verified bent passage. If the algorithm emits a centerline, check entire segments against all atoms. Five segments of the baseline native centerline collide. |
| [Twin hexagonal pores](../../../docs/content/benchlab/synthetic/twin_hexagonal_pores/index.md) | At 1.4 Å the two lumens are already separated in DFND. Recover two finite-hull regions with two end patches each. The 12 exterior `OpenConcavity` candidates belong to a separate interpretation question. |

The last two systems serve as integration controls outside the SQLite pilot.
Keep hull contacts on each region before introducing an exterior-solvent node.
Otherwise a trip out of one opening and back through another can appear to be
an internal connection. Inspect the raw graph, public feature identities and
recoverable supports against the same patch and path witnesses.

## Evidence for a production change

Record the geometry revision, probe and policy, how many cells each rule
settles, how many need exact fallback, and how many distinct faces are
computed. Measure elapsed time and peak memory for the complete query,
including patch construction and gluing, on the same inputs as the baseline.
The pilot measures geometric coverage. Protein prevalence, end-to-end speed
and a native/public graph correction are open.

Run the current executable controls from the checkout root.

```bash
python -m pytest tests/test_benchlab_tetrahedron_connectivity.py \
    tests/test_benchlab_separated_gates.py tests/test_benchlab_parallel_passages.py \
    tests/test_benchlab_twin_hexagonal_pores.py
```

The case tests exercise the baseline and its independent references. When
changing native behavior, first add tests for the required patch assignments
and paths above, then follow each result through `Topography`.
