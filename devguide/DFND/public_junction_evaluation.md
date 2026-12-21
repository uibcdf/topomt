# Evaluate physical junction extents from a parent Channel

21 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[#37](https://git.uibcdf.org/MolI/topomt/issues/37) ·
[#38](https://git.uibcdf.org/MolI/topomt/issues/38).

Stage 6 starts with
[`Topography.evaluate_feature_junction`](../../docs/content/user/reading_topography.md#do-these-cuts-delimit-a-junction).
The caller supplies a center and named triples of planar cuts in
the captured frame. The evaluator accepts a strict Channel with
exactly three physical openings. It retains the parent and mouth
IDs, result and mesh keys, frame, probe radius and attribution.
Every section belongs to the physical patch that contains its
interior station. An unavailable station invalidates its own
alternative and its input index is returned.

All available triples are represented in one exact spatial
arrangement so their piece identifiers can be compared. Each
triple blocks its selected patches independently, including
their fragments in the other planes. The
[incidence rule](../../topomt/dfnd/feature_junctions.py)
is shared with the BenchLab selection. It requires a single
mouthless piece directly incident to each of the three separate
single-mouth pieces. The supplied center must belong to that
piece and lie off the selected barriers. Record any additional
pieces and rejected triples with their reasons.

Equivalent admitted extents share one record. The common extent
is the intersection of those supports, and the possible extent
is their union. Compute connected groups of the common parts with
every admitted barrier applied. The disputed volume measures the
difference between the possible and common extents using disjoint
parts. It depends on the supplied alternatives. The optional
volume calculation preserves the bounds and original wet-region
fractions. If the input result does not retain a strict captured
geometry, report an unavailable evaluation.

The [graph hypotheses](motif_extent_delivery.md#refined-bend-spatial-junctions-and-public-queries)
remain available through their existing query. This evaluation is
a parent measurement at supplied boundaries. Use the
[channel motif query](public_channel_motifs.md) to generate the
wall and turning-route proposals and check them with the shared
arrangement and incidence rules.

## Reproduction and qualification

Run the account's `MolI_dev@3.14` environment with a single
worker. The [BenchLab driver](../../devtools/benchlab/public_junction_evaluation.py)
reads the frozen center and triples from the registered panel,
matches the captured result and checks the returned volume bounds.
The independent scientific reference remains the
[junction decision study](junction_decision.md).

```bash
python -m devtools.benchlab.public_junction_evaluation dogleg dogleg.json.gz
python -m devtools.benchlab.public_junction_evaluation y235 y235.json.gz
```

Use the same route for `y240`, `north_dogleg` and `dogleg_larger`.
Pass `--backend rust` to replay with the Rust strict clipping
companion. Both graph captures use the same SciPy/Qhull triangulation.
In all five captures the public call reproduced the accepted alternatives
and the number of distinct extents, with one connected common group.
Its common, possible and disputed volume intervals overlapped the
independent bounds for each capture. Receipts were byte-identical with
Python and Rust clipping.
The two replays of the Y at 2.40 Å, each including capture and volume
calculation on one CPU, took about 152 s and used at most 303 MiB peak
RSS. Volume integration is opt-in for a routine query.

The [panel receipts](../../docs/content/benchlab/synthetic/branched_tube_y/public_junction_evaluation_v1.json.gz)
retain the decision, keys, mouth IDs, groups and volume bounds
(SHA-256 `2adf88b1a8498b8eabf623a0f718caa5c43b52ae45fd81ec5a80b9bcbb856c56`).
The Rust strict clipping companion used for the replay had SHA-256
`98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2`.
The [public query tests](../../tests/test_feature_junction_evaluation.py)
cover a two-opening parent, a center on a selected barrier, an
unavailable station, equivalent extents and provenance on a renamed
parent. The focused regression run passed 34 tests across junction
hypotheses, physical cuts, terminal incidence, the reading guide and
the report protocol. Full-suite and Python matrix checks remain part of
the stage 6 delivery checkpoint.
