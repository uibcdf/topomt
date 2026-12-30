# T-Ruxy CPU receiver and public capture identity

30 December 2026 · [TopoMT #198](https://git.uibcdf.org/MolI/topomt/issues/198)
· [CPU handoff](https://git.uibcdf.org/MolI/topomt/issues/198#issuecomment-22926)
· [Independent order comparison](https://git.uibcdf.org/MolI/topomt/issues/198#issuecomment-22943)

## Verified receiving scope

The current static receiver accepts the ordinary CPU mesh from the
existing T-Ruxy editable as an explicitly selected provider. This
verification covers the three archived inputs, one probe of 0.14 nm,
the `shared_faces` wet query, `face` dry adjacency, and the ABI-1 Rust
clipper with one worker. The tied `separated_gates` run uses opt-in
symbolic handling for T-Ruxy. The molecular runs use strict handling.
SciPy/Qhull remains DFND's default and comparison reference. Session,
trajectory, other dry policies and alternate subdivisions require
their own evidence.

The loaded editable in `MolI_dev@3.14` reports `trux` 0.1.0 and
`705bea336356da6e08a294481b7cbd3102063041e8280937673e6e50cedf8bf7`.
The adjacent checkout points to `e411523cca3be7cd4564f0579eb6071d4b2f8426`
with documentation work in progress. Both arms use the read-only
clipper `bd106459736d2601d744467c0a737f5cb74729bab27a69870ebac8300757e1fc`.
The scientific TopoMT source is `07942155d92794174fafb8da3a0d29a705fabb1e`.
The replay adds an optional diagnostic after the timed query and
public projection. Python 3.14.10 and SciPy 1.18.1 provide the baseline.

## Repeat and snapshot results

All 14 normalized signatures matched in each pair. The new runs also
reproduced the native dry-row fingerprints and both atom-supported dry-row
fingerprints from the independent report. The synthetic passage is separate
with either mesh. Saving and reloading each of the six local snapshots
preserved the feature registry and order, feature-to-support mappings,
source-atom memberships, parent selectors, contextual supports, provider
record and dry row order exposed by each dry bank.

| Input | Public features matched by support | Public IDs equal in this pair | Dry face rows | Dry support order equal across providers |
| --- | ---: | --- | ---: | --- |
| `separated_gates` | 4 | Yes | 0 | Empty |
| 2PK4 | 29 | Yes | 8,056 | No |
| 5CNA | 153 | Yes | 93,028 | No |

The multisets of atom-defined dry contacts agree exactly. The contextual
keys remain provider-specific in all three pairs. TopoMT can receive
this provider order without a canonical reordering of the mesh or the
dry rows. The equality of the feature IDs is an observation on these
three pairs. The [complete receipts](../evidence/truxy_cpu_public_readback_2026_12_30.json)
include the checks of identifier-to-support mappings, standardized input hashes
and the original comparison identities.

| Input and provider | Prepare (s) | Triangulate within prepare (s) | Strict query (s) | Register (s) | Total (s) | Peak at completed query (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `separated_gates`, SciPy | 0.810 | <0.001 | 0.019 | 0.028 | 0.857 | 278 |
| `separated_gates`, T-Ruxy | 0.790 | <0.001 | 0.018 | 0.029 | 0.837 | 277 |
| 2PK4, SciPy | 1.648 | 0.014 | 2.501 | 0.444 | 4.593 | 366 |
| 2PK4, T-Ruxy | 1.598 | 0.004 | 2.607 | 0.443 | 4.648 | 367 |
| 5CNA, SciPy | 9.656 | 0.181 | 38.711 | 2.679 | 51.046 | 1,174 |
| 5CNA, T-Ruxy | 8.749 | 0.046 | 40.102 | 2.558 | 51.410 | 1,188 |

The six observations ran sequentially on one pinned CPU with one numerical
thread. The preparation includes input handling and mesh intake. The
peak for the full process, including the saved readback, stayed below
2 GiB. The single paired clocks record the split of costs and do not
establish a complete-query speedup. The targeted provider, receiving,
dry-adjacency and DFND documentation panel passed 26 tests.
The warnings-as-errors Sphinx build for `e45eec7a` produced 653 pages
in 107.10 s. The offline verifier checked 340,658 local links with
notebook execution disabled. Both edited chapters were inspected in HTML.

## Identity contract

Retain registry IDs, the provider, spatial contexts and native order within
each capture and its trusted snapshot. When comparing providers on the same
prepared geometry and mesh supports, use the exact wet support for a parent.
Use the opening support together with its parent support for a mouth. Use the
unordered pair of cell atom quadruplets and the common face's atom triple for
a dry link. Keep the source atom map and, where needed, compare the contact
geometry. Local `face_id`, `tetrahedron_id` and row positions are useful
selectors within their capture. Contextual result and component keys also
retain the provider identity. A correspondence across different subdivisions
requires separate geometric evidence.

The [public provenance guide](../../docs/content/dfnd/results_and_provenance.md#different-identities-answer-different-questions)
and [dry topology guide](../../docs/content/dfnd/dry_topography.md)
describe these lookup rules for readers.

## Reproduction

Use fresh scratch, one CPU worker and one numerical thread. The receiver
checks the archived PDB hashes. The expected clipper is in the shared
TopoMT development area. The command times input and substrate preparation,
strict querying and registration before measuring the registry's trusted
save and reload.

```bash
out=$(mktemp -d)
clip=/fast_data_2/MolI/topomt/local_data/benchlab/dfnd-single-worker-support-batches-2026-12-22/clipper/_dfn_clip.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 RAYON_NUM_THREADS=1
for case in separated_gates 2pk4 5cna; do
    for provider in scipy trux; do
        python -m devtools.benchlab.trux_clipper_replay "$case" "$provider" \
            "$clip" "$out/$case-$provider.json" --probe 0.14 --public-readback
    done
done
```
