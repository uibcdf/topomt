# Five spherical walls in the static DFND handoff

31 December 2026 · [#38](https://git.uibcdf.org/MolI/topomt/issues/38)
· [#178](https://git.uibcdf.org/MolI/topomt/issues/178)
· [#180](https://git.uibcdf.org/MolI/topomt/issues/180)

**Decision.** Accept these 26 system–probe pairs for connected free
regions, hull openings, strict family projection and trusted readback.
The five catalogue probes also pass the contact comparison after
installation. Keep the current promotion rules. In particular a
`Channel` with many disconnected openings need not have a tubular
arm per opening. The [reader comparison](../../docs/content/benchlab/synthetic/shell_comparison.md)
gives the probe thresholds and an executable example.

## Ten checks completed

These checks advance the [static handoff](../topography_implementation_route.md#ten-milestones-for-the-static-handoff).
They complete the wall sampling group in the [catalogue queue](static_projection_gates.md#benchlab-and-catalogue-inventory).
At this checkpoint 15 source profiles remained. The subsequent
[multiple-interior checks](layer_controls_2026_12_31.md) cover six
of them. General shape promotion retains its own gate.

| Check | Evidence |
| --- | --- |
| 1. [Dense shell](../../docs/content/benchlab/synthetic/hollow_sphere_void/index.md) | One enclosed region at 1.4 Å. Two openings become three between 0.729026 and 0.729027 Å. |
| 2. [One cap](../../docs/content/benchlab/synthetic/hollow_sphere_pocket/index.md) | Three free face patches make one polar mouth at 1.4 Å. It closes between 3.576222 and 3.576223 Å. |
| 3. [Porous shell](../../docs/content/benchlab/synthetic/hollow_sphere_leaky/index.md) | One connected region with 77, four and zero openings at 1.0, 1.4 and 1.8 Å. |
| 4. [Sparse shell](../../docs/content/benchlab/synthetic/pathological_undersampled_sphere/index.md) | Three genuine gaps on the 59-site export at 1.4 Å explain the historic shape warning. Preserve the original catalogue run as a different query. |
| 5. [Two caps](../../docs/content/benchlab/synthetic/two_openings_open/index.md) | The negative-y exit closes first. Both transitions preserve the interior and change the registered family. |
| 6. Seal and loss of fit | Separate strict bounds on the last free boundary position and last free position anywhere. Five probes above the latter leave the dry graph intact. |
| 7. Opening histories | 100 aperture observations, 171 free face patches and 15 links between successive cuts. Re-query one exact position per aperture, including both daughters of each sampled split. |
| 8. Atom and dry ownership | Rebuild source support and dry adjacency at all cuts. Check public support, wall and contactable lists at the five catalogue probes. |
| 9. Topography | Python and stock Rust reproduce the same receipts on SciPy/Qhull. Check the origin, mouth reciprocity, registered patch membership, wet and dry graphs and saved records. |
| 10. Installed execution | The isolated wheel reproduces every cut and the reader example. The shared environment and production engine are unchanged. |

## Why the radius sweep is admissible

The [panel](../../devtools/benchlab/shell_panel.py) verifies the original
ordered PDB and receives the exact ratios of the binary64 coordinates,
radii and probe in nm. The hull is the closed convex hull of the
atomic centers. The 103-site shell needs the validator's explicit
triangular allowance for its 202 facets. No surface area, volume or
uncertainty in the physical PDB is inferred from numerical precision.

The original all-plane proposal for the largest case reached its 120 s
pilot limit under load. The [bounded local proposal](../../devtools/benchlab/shell_proposal.py)
clips in integer homogeneous coordinates. Plane distance orders the work.
Every original constraint remains in the problem. The proposal uses
a cell owner to predict clear edges. The unmodified
[checker](../../devtools/reference_validator/verify/power_cells.py)
reconstructs vertices from plane triples and tests the full plane,
site, edge and boundary inventories. It must accept before reuse.
The octahedron controls compare the complete proposal with the
original at three probes and require rejection after deleting a vertex.

For a uniform site radius *a*, the difference between any two squared
power functions cancels the common subtraction of *(a + r)²*. All
clipped cells therefore stay fixed for a probe radius *r*. Start at
zero. Shrinking the free set as the probe grows cannot restore an
edge or vertex excluded at zero. On the checked skeleton let *q* be
the squared distance to the owning site at a vertex or at the closest
point on a whole edge. Keep the element exactly when *q* exceeds
*(a + r)²*. A tied contact blocks passage. The
[filtration](../../devtools/benchlab/shell_reference.py) checks the
complete zero-probe partitions, then computes connected sets separately
on the full complex and on the hull. The established convex-cap
skeleton result applies at each cut.

The maximum squared distance on each clipped cell or its intersection
with a hull plane occurs at a vertex. Take the largest boundary value
and largest overall value separately. Convert the square roots minus
*a* to outward brackets and recheck both endpoints after unit conversion.
The last-exit threshold concerns the whole hull. The center is a
separate point query. All occupied cuts here have one free component
and a free origin. The [multi-component receiver](../../devtools/benchlab/layer_replay.py)
uses explicit ownership and a separate witness for each region.

The boundary sweep inserts tied vertices before tied edges as the
probe shrinks. It records net changes of count. Between selected cuts,
the larger-probe patch is a connected subset of exactly one earlier
patch. The [receiver](../../devtools/benchlab/shell_replay.py) matches
hull-plane groups and locates each reference position on both captures.
IDs are local to a query. On the dense shell planes 28 and 44 separate,
while 59 keeps its own opening. On the porous shell four openings at
1.4 Å map to three earlier mouths. This evidence qualifies the sampled
incidences. An event with unchanged total count can escape a count-only sweep.

Two fresh fixed-probe certificates bypassed the zero-probe reuse step.
Both reproduced region count, all patch plane sets and wall owners.
To repeat, replace the probe on the source box with `probe_nm(model, r)`,
build the hull, call `propose` and pass its output to `CheckedTopology`.
Compare the union of `domain_plane_index` within each boundary patch
and the first region's `cell_supports` to the matching archived cut.

| Case and probe (Å) | Regions | Openings | Sites on wall | Certificate digest |
| --- | ---: | ---: | ---: | --- |
| Dense 0.729027 | 1 | 3 | 103 | `c279971fc60eeea37e2a866643f7a2b4b21a0be901cea238b3e2b3df6eb31b6a` |
| Porous 1.0 | 1 | 77 | 89 | `4197b851a855c10bcaac999eed41cab85736eab6182942f8df8bfb8d9cf6c4e2` |

## Atoms and dry support

A distinct site owns its own center in this equal-radius hull.
A strict free vertex in its full-dimensional cell admits nearby free
interior points. Segments from the site to those points cross its
expanded sphere on a positive patch inside the cell. Conversely, a
wall patch with an adjacent strict free part implies a free vertex by
convexity of squared distance. This proves wall ownership for the one
connected free region at these cuts. All sites occur on the wall
here. Do not generalize equality of wall and contactable atoms to a
component with limiting contacts of lower dimension.

| Input | Probe (Å) | Support | Wall | Contactable | Dry cells | Dry components | Face edges |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Dense | 1.4 | 22 | 103 | 103 | 253 | 1 | 385 |
| One cap | 1.4 | 24 | 96 | 96 | 229 | 1 | 347 |
| Porous | 1.8 | 27 | 89 | 89 | 209 | 1 | 306 |
| Sparse | 1.4 | 39 | 59 | 59 | 85 | 6 | 88 |
| Two caps | 1.4 | 33 | 89 | 89 | 188 | 1 | 273 |

The wet graph contributes 1,429 local region witnesses over all cuts.
The dry complement contains 5,221 cell observations and 7,832 face edges.
The check independently rebuilds ordinary face incidence from the
full-dimensional dry carriers and verifies connected ownership.
Alternative dry adjacency, chemical labels, channel axes and
subfeature promotion remain outside these tests.

## Installed replay

Source `5c263516a588995d0b8a8ea9f9feb6ae27cda517`, Linux, Python 3.14.10,
SciPy 1.18.1 and NumPy 2.5.5. The [source profile register](../evidence/synthetic_source_profiles_v1.json)
preserves all input digests. The installed copies of all 73 PDBs and
four demonstration PDBs matched the clean source byte for byte.

| Artifact | SHA-256 |
| --- | --- |
| TopoMT 0.5.0+1386.g5c263516 | `4c9f47cc03933ee333a3e3324f84a6f7f2150c9c751f5d9a9465c7d5dac1275a` |
| topomt-dfnd-rust 0.1.0 wheel | `a03e90e42320b36c444ff1f5fd38b16ec0a7ca21742f5b9b264fe469c6912c4f` |
| Loaded stock extension | `dc1b57e0c4a2e306da4fe993569146166a03a50f06ec97cbeea313eb7e2124a8` |

Use the [clean single-hook recipe](depression_controls_2026_12_31.md#installed-replay)
with versioningit 2.3.0, the revision above and a fresh stock companion
from `devtools/benchlab/rust_clipping`. The installed metadata and
module version agree with the VCS-derived version. The checkout and
shared editable retain their earlier version differences under
[#74](https://git.uibcdf.org/MolI/topomt/issues/74).

Set `root` to the study checkout, `out` to a fresh scratch directory
and `target` to the isolated wheel installation. Use absolute paths.
Run one case at a time with one numerical thread and one worker.
The comparison requires ordinary Python assertions.

```bash
case=hollow_sphere_void
python -m devtools.benchlab.shell_panel "$case" "$out/ref.json"
python -m devtools.benchlab.shell_replay "$case" --backend rust --reference "$out/ref.json" --output "$out/result.json"
cmp "$out/result.json" "docs/content/benchlab/synthetic/$case/reference_v1.json"
python -m devtools.benchlab.shell_replay "$case" --backend python
(cd "$out" && PYTHONPATH="$target:$root" python -m devtools.benchlab.shell_replay "$case" --installed "$target" --backend rust --contacts)
```

Repeat separately for `hollow_sphere_pocket`, `hollow_sphere_leaky`,
`pathological_undersampled_sphere` and `two_openings_open`.
Each receipt contains the complete model and proof digests, the two
exact squared thresholds, the count history digest, the last five
count changes, selected cuts, reference positions and public observations.
The [archive tests](../../devtools/tests/test_shell_replay.py) pin the
canonical receipt digests. Regenerate detailed proof data as needed.

| Input | Cuts | Installed elapsed (s) | Peak RSS (KiB) |
| --- | ---: | ---: | ---: |
| Dense | 6 | 68.93 | 342,972 |
| One cap | 4 | 63.80 | 314,748 |
| Porous | 6 | 74.96 | 325,724 |
| Sparse | 4 | 43.66 | 308,020 |
| Two caps | 6 | 61.03 | 319,688 |

Each row includes imports, all strict captures, comparisons, trusted
readback and one detailed contact query on the restored catalogue
capture. These are single process observations on a shared host.
A preliminary timed dense-shell run spent 1.20 s of process CPU
on the standard strict query and 54.14 s on one contact query before
its 75 s wall limit interrupted a second contact calculation. Keep
detailed contacts explicit. Profile their wall and area construction
separately from triangulation before optimizing. The installed runs
above all finished with a 160 s per-process ceiling, 3 GiB address
space and low scheduling priority.

The two focused groups passed 106 tests, Ruff and focused mypy. The strict
one-worker Sphinx build with notebook execution disabled produced
674 HTML files. All ten study downloads matched the source bytes
and 162 link targets in the seven affected articles resolved. The
published code example ran separately against both source and wheel.
Full-suite, notebook execution, other platforms and release packaging
retain their own qualification.
