# Public finite section exits

21 December 2026 · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180)
· [Panel and acceptance criteria](public_section_exits_protocol.md)
· [BenchLab](../../docs/content/benchlab/synthetic/local_exits_and_walls.md#read-straight-exits-from-topography)

| Milestone | Verified result |
| --- | --- |
| Independent tube, groove and lattice controls | Seven tube stations have four blocked directions each and the terminal sides communicate. Seven groove stations each have one upward exit. The separate wall and strip certificates cover intervals between the stations. Both partial lattices show no transverse hit at the inner entrance and two clear directions at the two deeper stations. |
| Exact evaluation on the registered parent | All 108 rays match the independent first hull intersection and segment check. The public results preserve their region, patch and opening IDs. A station with no owned exit reports an unresolved result. The exact-contact regression at a complete lattice edge blocks the ray when the probe touches an atom at the hull. |
| Selected terminals and actual exits | The crossing recovers the other two arms after either choice of terminal pair. Two exits through distinct terminal patches share a physical opening on each partial lattice. On the complete lattice, the edge crossing retains both roles and reports ambiguity while keeping one physical opening. |
| Offset aperture transfer | At `65/512 nm` both center observations have no sampled exit to the outer hull. The reference accepts the straight segment to the first span on the original model. On the shifted geometry it accepts the two legs through the shifted aperture and rejects the old chord. A local path to that span concerns a different destination from an exit to the hull. |
| Public and sample-cost qualification | Python and Rust produce the same archive. The reader links each result to the original wet and dry support and feature registry. The check is opt-in and uses the captured graph without a new triangulation or power-cell partition. |

The regular partial lattice's center comparison is informative. Its +X
and +Z rays hit the same patch (228). That station cannot define two
disjoint patch groups from those hits. Keep the observation. The
registered deepest entrance station gives disjoint patches on both
partial lattices and supports the two-terminal test.

Both archive runs were sequential in `MolI_dev@3.14` on Ixtlilton,
single worker and thread. The Python replay took 11.79 s and 324,464 KiB
peak RSS. Rust took 9.21 s and 324,320 KiB. These totals include input
and graph setup, public reads and the independent replay. The optional
query alone took 0.009–0.185 s per request across the two replays, including
graph checks, preparation, ray casts and ownership lookup. Requests had
one to seven sections. The Rust companion built in task scratch from
`155e93dd` had SHA-256
`98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2`.

```bash
python -m devtools.benchlab.public_section_exits "$scratch/python.json.gz" --backend python
python -m devtools.benchlab.public_section_exits "$scratch/rust.json.gz" --backend rust
cmp "$scratch/python.json.gz" "$scratch/rust.json.gz"
```

The [download](../../docs/content/benchlab/synthetic/artifacts/local_exits_v1/public_section_exits_v1.json.gz)
is shared by the two replays and has SHA-256
`3cadcfa19ca4c3b4608996d16fad7038662d9b9d9b9607ff49bd398a09440684`.
The [following measurements](feature_and_motif_development_plan.md#catalogue-review)
resolve connected transverse sections or slabs where the sampled rays
miss an exit, and review structural banks and their contacts. This
panel qualifies the sampled result within stage 6. The stage remains
open for those independent checks and the catalogue review.

The focused Python 3.14 run passed 99 tests, including both clipping
backends, the exact hull tangency, the new reader example and the
previous route, wall, passage and reporting checks. Ruff, scoped mypy
and the two offline indexes passed. Full-suite, platform and release
matrix checks stay with the regular project checkpoint.

The full reader replay for the tube passed separately in 102.36 s.
The strict Sphinx build at `053740190c39f4236dcadeeb8f0ffbf13d6646f1`
passed with warnings treated as errors. The local site check verified
549 HTML pages and 240,220 local links with notebook execution
disabled. The copied download matched the original bytes. The two
reader examples were executed by pytest.

The wheel built in a disposable checkout of the same commit had
SHA-256 `4b38600509063877c04811b43c06b61f527f7875f6834549cda0adb620635511`.
It reproduced the edge witness at `(1/2,1/4,1/2) nm`, its two terminal
roles and its one physical opening from the installed public query.
The changed runtime modules matched the source bytes. The generated
`topomt/_version.py` was the only modified file in the build checkout.
The installed version and distribution metadata agreed on
`0.5.0+1076.g05374019.dirty`. The disposable wheel, Rust build and HTML
workspace were retired after these checks.
