# Physical wall and structural shores on a selected slab piece

21 December 2026 · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180)
· [Frozen protocol](slab_boundary_protocol.md)
· [BenchLab](../../docs/content/benchlab/synthetic/local_exits_and_walls.md#identify-the-wall-and-dry-banks)

`include_boundary=True` on `Topography.get_feature_section_access()`
operates on the same slab, atomic geometry and connected piece that
produce the access result. Integrate the spherical patches in the
clipped power cells, using the piece labels at their strictly free
vertices. Retain both the expanded-sphere area and its rescaling to
the corresponding original atom. Integrate the planar cap faces in
the closing flux. Only the spherical patches contribute to wall area.

Use the original strict common subdivision for structural shores.
Clip each shore to the slab's cap planes. To retain it, check positive
polygon area and occupancy of its incident wet tetrahedron by the
selected piece. Intersect that tetrahedron with the selected piece's
clipped power cells and retain an exactly free witness in their
intersection. Record the original dry tetrahedron, bank key and
positive-area polygon. A wall atom can carry the source IDs of its
incident banks by membership. Each curved area remains on its atom.
Positive reach of the probe body onto the shore has its own geometry.

| Profile | Wall atoms | Center wall (Å²) | Atom contact (Å²) | Shores / banks | Clipped shore area (Å²) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tube, central 3 Å at 1.4 Å | 22 | 6.100579 | 2.004191 | 10 / 1 | 62.370131 |
| Groove, central 3 Å at 1.4 Å | 12 | 33.043128 | 10.855483 | 14 / 1 | 57.852093 |
| Lattice, `++` lane at tangency | 4 | 24.543693 | 3.926991 | 0 / 0 | 0 |
| Crossing, 0.39–0.50 Å | 8 | 1.550413 | 0.506257 | 2 / 2 | 0.138452 |
| Crossing, 0.30–0.50 Å | 14 | 7.555511 | 2.467106 | 16 / 3 | 5.430580 |

At the same probe and slab width, the open groove has more curved wall
than the confined tube. The lattice lane remains confined without a
single structural shore. In the narrower crossing, one of eight wall
atoms belongs to neither incident dry bank. In the wider crossing,
physical wall area and the number of adjacent dry banks both increase
while the two side-arm exits become reachable. The groove's central
clipped polygons and measured areas also agree under `face` and
`positive_area`. The returned bank identities follow the selected
original dry graph.

The independent comparison reconstructs checked whole-hull power cells
and verifies the vertices of the cut support. For the narrow crossing,
the central region is separated from the side pieces by fully covered
planes at `y=±1/4 nm`. The verifier checks those planes over the
whole slab cross section. The comparison uses per-atom spherical
areas, including a separate interval on the atom surface, and checks
the structural polygons by independent clipping and exact point fit
in their incident wet tetrahedra. The analytical quarter belts and
the tangent lattice lane are regression controls. The groove's wall
result also agrees with its earlier independently checked 3 Å profile.

```bash
python -m devtools.benchlab.slab_boundary_study "$scratch/python.json.gz" --backend python
python -m devtools.benchlab.slab_boundary_study "$scratch/rust.json.gz" --backend rust
cmp "$scratch/python.json.gz" "$scratch/rust.json.gz"
```

The [BenchLab archive](../../docs/content/benchlab/synthetic/artifacts/local_exits_v1/slab_boundary_v1.json.gz)
has SHA-256 `8806c8e422d4a4a5ebb3f3aa3cf71c1c1532f8fc82791ccc0389abea584bbbb9`.
The two replays retain the original wet and dry identities and public
registry keys on both sides of the optional measurement, and their
archives are byte-identical. On Ixtlilton, the six sequential profiles
took 59.90 s and 331,116 KiB peak RSS in Python and 57.52 s and
324,060 KiB in Rust, with one worker and one numerical thread per
replay. These totals include the independent reference. The optional
public query took 0.047–1.355 s per profile. The isolated Rust build
from `a7e3b3af` had SHA-256
`98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2`.

These conclusions apply to the selected pieces and supplied slabs. Route-wide localization,
body reach onto these shores and catalogue changes remain separate work.

The focused Python 3.14 run passed 75 tests across wall area, section
access, structural contacts, dry support and the executable
reader example. Both strict backends were available. Ruff, targeted
mypy and both offline indexes passed. Full-suite, platform and release
matrix checks remain with the regular project checkpoint.

The strict Sphinx build for `26d5f68a085551e6353fed9094263ee7e3a46f02`
passed with warnings treated as errors. Local validation checked 549
HTML pages and 240,240 links with notebook execution disabled. The
download in the built site matches the BenchLab digest above. Pytest
executed the new reader example.

The wheel built from the same commit reproduced the confined lattice
lane, its four wall atoms and zero structural shores from the installed
public query. The changed runtime modules matched the source bytes.
The installed version and distribution metadata agreed on
`0.5.0+1080.g26d5f68a.dirty`. The build-generated `topomt/_version.py`
was the only changed file in the isolated source checkout. The wheel
SHA-256 was `937be69047f9075e1a971fe94359684a31c96bd07b65794b8ac50717bba7226b`.
The scratch wheel, Rust build and HTML workspace were retired.
