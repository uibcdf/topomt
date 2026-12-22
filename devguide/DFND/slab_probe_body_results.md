# Probe-body witnesses from confined and exposed route windows

21 December 2026 · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180)
· [Frozen protocol](slab_probe_body_protocol.md), commit `e9a6f430`
· [BenchLab](../../docs/content/benchlab/synthetic/local_exits_and_walls.md#what-can-the-probe-body-reach-from-a-window)

The source is the connected piece containing the chosen station in an
existing route slab. The tube uses the central 3 Å slab at a 1.4 Å probe.
The crossing uses the original 0.30–0.50 Å window on the west–east line
at a 0.9375 Å probe. Both results reproduce the wall atom IDs, clipped
structural shores, original openings, wet and dry identities and public
registry of the previous wall study.

| Observable | Confined tube | Exposed crossing |
| --- | ---: | ---: |
| Supporting original wet tetrahedra | 5 | 20 |
| Atoms in that support | 8 | 19 |
| Atoms with a verified limiting contact | 22 | 14 |
| Contactable atoms outside the support | 14 | 0 |
| Original shore polygons tested | 76 | 86 |
| Structural shores incident to the piece | 10 | 16 |
| Structural shores with verified reach | 8 | 16 |
| Other parent shores with verified reach | 7 | 4 |
| Reached shores with a dry witness beyond a cap | 8 | 20 |
| Distinct dry cells with a positive volume certificate | 13 | 13 |

Every verified atom contact in these two windows has positive area and
matches the lined wall from the frozen study. In the tube, atom 28 is one
of the 14 contactable atoms outside the original tetrahedra occupied by
the selected piece. In the crossing, five of the 19 supporting atoms
have no contact from the selected piece. The archive keeps the exact
contact point or defining chord with source atom IDs and the original
supporting wet cells, so the two selections can be recovered independently.

The shape of the candidate shore is that of the **original** polygon. The
center stays inside its selected piece. For each positive shore, a single
exact placement covers both a point in the relative interior of the shore
and a point strictly inside the original dry cell. The tube has two
structural shores whose reach is excluded and seven additional reached
polygons. The crossing reaches four additional polygons. The deepest
recorded dry point beyond a virtual cap is 1.121 Å past it in tube dry
cell 139 through shore 211, and 0.750 Å past it in crossing dry cell 46
through shore 576. These distances are demonstrated
placements and bounds from below on how far the body can extend there.

Each dry cell contributes the largest certified sub-tetrahedron found
for it. The sum of those disjoint subsets is at least
`9.75 × 10⁻⁴ Å³` for the tube and `2.88 × 10⁻⁹ Å³` for the crossing,
rounded down for display. These are conservative positive certificates.
The full swept volume, upper bounds and farthest possible reach remain
separate measurements. All searched shores in this panel received a
positive witness or an exclusion within the four-cut per-source budget.

```bash
python -m devtools.benchlab.slab_probe_body "$scratch/body-python.json.gz" --backend python
python -m devtools.benchlab.slab_probe_body "$scratch/body-rust.json.gz" --backend rust
cmp "$scratch/body-python.json.gz" "$scratch/body-rust.json.gz"
```

In `MolI_dev@3.14` on Ixtlilton, Python took 25.87 s with 306,148 KiB
peak RSS. Rust took 23.96 s with 310,292 KiB peak RSS. Each run used one
CPU and one numerical thread. The isolated Rust clipping binary had
SHA-256 `9b250c00b309b999c4c84cae6e409c9fcfd4875c00614ff8859fcc54676f1069`.
Both produced the same [archive](../../docs/content/benchlab/synthetic/artifacts/local_exits_v1/slab_probe_body_v1.json.gz),
SHA-256 `428b72e243e78458431c94dc172a9aa6ba2ff8c43a8dd8fcc06fcc032ce7d33b`.
The focused route, section, shore, atom-contact and reporting suite passed
78 tests. Ruff, targeted mypy and the offline report indexes passed.
The earlier wall and structural-shore archive also reproduced byte for
byte. The serial Sphinx build at `2906375c` passed with warnings treated
as errors, using documentation extensions available from the local
`topomt-dev` prefix. Site verification covered 549 pages and 240,267
local links. The generated download matched the checked-in archive.
