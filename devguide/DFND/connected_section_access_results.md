# Connected access through a transverse section or slab

21 December 2026 · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180)
· [Protocol](connected_section_access_protocol.md)
· [BenchLab](../../docs/content/benchlab/synthetic/local_exits_and_walls.md#allow-a-turn-within-the-section)

`Topography.get_feature_section_access()` takes a free interior station
on an existing strict wet feature. Without slab limits, motion stays in
the section. With limits, motion can visit any point in the closed slab
that has strict atomic clearance. Construct exact planar power cells or
clip the full hull to both caps before constructing the spatial cells.
Group the free vertices on each resulting skeleton. For the original
hull, every connected free contact has a free vertex on a clipped
facet: in a convex cell of one power site a strictly free point of that
facet reaches a vertex along a direction away from the atom. Use the
captured atlas to associate those vertices with the original patches.
An unassigned original-hull witness prevents a negative conclusion.

| Control | Result |
| --- | --- |
| Four-arm crossing, 0.32 and 0.40 Å | At 0.32 Å both perpendicular side arms are accessible in the section despite the four blocked sampled rays. At 0.40 Å three pieces of the same original `Channel` lie in the plane. The station's piece reaches neither original arm. Matches the independently checked section archive. |
| Crossing slabs | The 0.39–0.50 Å slab has three pieces of the original parent. The station's piece reaches both virtual caps and has no original hull access. The 0.30–0.50 Å slab merges those pieces and reaches openings 2 and 3. Independently checked polylines first move to the 0.32 Å section, then turn within it to the two side openings. |
| Complete three-layer lattice | At half-widths 1.5625 and 1.875 Å, four distinct pieces reach the artificial caps. At 1.875 Å disks cut from expanded spheres are tangent on the limiting planes. At half-width 2.1875 Å one piece reaches the caps and 16 original openings. The independent 3D reference agrees on both the component count and the original faces reached. |
| Dense tube and surface groove | At the registered midpoint and probe of 1.4 Å the tube's section has no original hull access. The groove's upward exit belongs to opening 1. The continuous wall and strip certificates apply to their recorded intervals beyond these samples. |

The five slab checks independently reconstruct the clipped box and
verify its power-cell partition. Reference vertices on its virtual caps
are kept separate from vertices on the original hull. Original hull
nodes locate openings in the captured result. The initial lattice test
assumed that all three slabs had zero original exits. The independent
geometry confirmed zero at the two narrower widths and 16 at the third.
The regression asserts the two outcomes. It uses a reversed, rescaled
normal and keeps the selected lane fixed.

Python and Rust agree for all nine window queries. The case record
compares the original wet and dry support and feature-registry identities
before and after each read. On Ixtlilton, one worker with a single numerical
thread per replay took 17.18 s and 318,892 KiB peak RSS in Python and
15.86 s and 312,432 KiB in Rust. Individual public queries took
0.014–0.130 s across the controls, including capture checks and point
location. The full run also builds reference proofs. The Rust companion
built from base `ae801710` has SHA-256
`98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2`.

```bash
python -m devtools.benchlab.connected_section_access "$scratch/python.json.gz" --backend python
python -m devtools.benchlab.connected_section_access "$scratch/rust.json.gz" --backend rust
cmp "$scratch/python.json.gz" "$scratch/rust.json.gz"
```

The [result](../../docs/content/benchlab/synthetic/artifacts/local_exits_v1/connected_section_access_v1.json.gz)
has SHA-256 `41ffefcbf8a6f60ae12e15cdc8b62f7d3570461168fc9c7952b1329244e5e8e9`.
It qualifies the connected-plane and slab readback on these controls.
Automatic route segmentation, the choice of slab width and general
catalogue promotion have separate acceptance criteria. At this point in
Stage 6 the next controls concerned wet support, structural dry bank
contacts and the physical wall of the qualified intervals. The
[closeout](stage_6_closeout.md) records their later delivery.

The focused Python 3.14 run passed 82 tests with both strict capture
backends available. It includes the new executable reader, the
normal-reversal and tangency controls, and prior route, clipping,
partition, opening and reporting regressions. Ruff, targeted mypy and
the two offline indexes passed. The full tube reader ran separately
and passed in 110.35 s. Full-suite, platform and release tests
remain with the regular project checkpoint.

The Sphinx build for `9d21ff0f9ec4a385d5f833dc32392ebebd12a39c`
passed with warnings treated as errors. The local site check verified
549 HTML pages and 240,231 local links with notebook execution
disabled. The copied BenchLab download has the original digest.

The wheel built from the same commit in a disposable checkout had
SHA-256 `d93d043238b92266da36fc7133f909c2077486e5f67e253a1bdbdc84b3cf6e99`.
The installed query reproduced four pieces without original hull access
at tangency and one piece with 16 openings at the wider slab. The
changed runtime modules matched the source bytes. The installed version
and distribution metadata agreed on `0.5.0+1078.g9d21ff0f.dirty`. The
generated `topomt/_version.py` was the only change in the wheel checkout.
The temporary wheel, Rust build and HTML workspace were retired.
