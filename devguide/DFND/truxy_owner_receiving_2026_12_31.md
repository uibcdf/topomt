# Exact owner selection in the static DFND replay

31 December 2026 · [TopoMT #198](https://git.uibcdf.org/MolI/topomt/issues/198#issuecomment-23116) · [T-Ruxy #13](https://git.uibcdf.org/MolI/truxy/issues/13)

**Accepted for opt-in BenchLab replay.** The [receiver](../../devtools/benchlab/trux_clipper_replay.py)
selects the inclusive 129–132 bit cutoff only in a fresh process with
the reviewed diagnostic binary, SciPy/Qhull, the original dry builder
and public readback. Keep the ordinary installation, Cargo recipes,
triangulator and public defaults unchanged. Review power centers on
demand (#19), planar signs (#16) and reuse across radii independently.

## Evidence

The [six receipts and arithmetic controls](../evidence/truxy_owner_receiving_2026_12_31.json)
use TopoMT `0d5ff9df`, Python 3.14.10 and SciPy 1.18.1 on Ixtlilton.
Every pair and the [earlier SciPy controls](truxy_cpu_public_readback_2026_12_30.md)
agree on all 14 normalized fields, exact graph and substrate hashes,
ordered dry contacts, registry order, result keys, public feature IDs by
support and source memberships. Preserve each capture's own context on
save and reload. The context hash includes the input occurrence and differs
between fresh captures. The [regression](../../devtools/tests/test_truxy_owner_receiving.py)
checks these comparisons on the archived records.

| Test at 0.14 nm | Comparison | Dry rows in order | Wide supports |
| --- | --- | ---: | ---: |
| separated_gates | Earlier clipper and fixed, both give separate | 0 | 0 |
| 2PK4 | Earlier clipper and fixed | 8,056 | 0 |
| 5CNA | Same diagnostic with BigInt and fixed | 93,028 | 858 |

On 5CNA, the 289 edges, 561 triangles and 8 tetrahedra took the exact
fallback with the switch off and the fixed path with it on. The independent
replay of the same 858 archived support requests in both orders gave one
exact digest. Its synthetic checks include equality and recovery at 133 bits.
The two smaller cases exercise compatibility only.

| 5CNA phase | BigInt (s) | Fixed (s) |
| --- | ---: | ---: |
| Preparation including triangulation | 11.988 | 11.307 |
| Strict query | 44.327 | 37.325 |
| Local partitions within the query | 27.619 | 20.938 |
| Public projection | 2.953 | 2.998 |
| Total through projection | 59.268 | 51.630 |

This was one pair, fixed first, one worker and one numerical thread at
idle scheduling priority. Peak RSS at the end of the query was 1,203,828
and 1,203,296 KiB respectively. Including fingerprints and trusted reload,
the processes peaked at 2,030,724 and 2,029,332 KiB. The single pair
supports further testing. Measure repeated alternating complete sweeps
before deciding on a packaged implementation or a speed claim.

## Replay on Ixtlilton

The [handoff](https://git.uibcdf.org/MolI/topomt/issues/198#issuecomment-23116)
includes the source archives, lock, Git bundle and build instructions.
Both checksum manifests and the bundle verified locally. The candidate
is `4c998680db0783d599ffaa8fed79e5d7f7267323` on `e411523c`. The
diagnostic SHA-256 is `26806f30dd45bfe79dc81fc1f775f7597906a791f35720fbc411b044ab6fa61e`.
The editable imported for provenance changed from `705bea33` on the
synthetic run to `6904202a` on the molecular runs. SciPy triangulated
every input. The clipper stayed fixed within the 5CNA pair.

After a resource check, set the numerical thread limits to one and use
a fresh output directory. Run one command at a time.

```bash
lab=/fast_data_2/MolI/topomt/local_data/benchlab
library=$lab/truxy-owner-candidate-2026-12-31/_dfn_clip.so
earlier=$lab/dfnd-single-worker-support-batches-2026-12-22/clipper/_dfn_clip.so
out=$(mktemp -d)
python -m devtools.benchlab.trux_clipper_replay 5cna scipy "$library" "$out/fixed.json" --public-readback --owner-search fixed
python -m devtools.benchlab.trux_clipper_replay 5cna scipy "$library" "$out/bigint.json" --public-readback --owner-search bigint
PYTHONPATH="$PWD" python "$lab/trux-wide-main-receiving-2026-12-25/check_wide.py" "$library" "$lab/trux-lattice-index-2026-12-22/5cna-geometry.json.gz" > "$out/wide.json"
```

For `separated_gates` and `2pk4`, use the fixed command with the respective
case name and a fresh output. For their earlier control pass `"$earlier"`
without the owner switch. Retire the scratch directory after comparison.
