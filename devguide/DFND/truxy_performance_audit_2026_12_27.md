# Where T-Ruxy can accelerate static DFND

27 December 2026 · [TopoMT #198](https://git.uibcdf.org/MolI/topomt/issues/198) ·
[#201](https://git.uibcdf.org/MolI/topomt/issues/201) ·
[#179](https://git.uibcdf.org/MolI/topomt/issues/179)

**Prioritize exact local geometry and reuse of verified work.** In an
instrumented 5CNA replay the call to SciPy/Qhull took 0.227 s of 61.093 s
through public projection. Building local supports took 23.654 s. Even
eliminating the triangulation call would save less than 0.4% in this run.
Direct tables can also save reconstruction work. The earlier
[paired provider comparison](trux_current_clipper_replay_2026_12_22.md)
measures that trade-off on 2PK4 and 5CNA.

The [31 December reception](truxy_owner_receiving_2026_12_31.md)
checks the first candidate on complete queries and isolates its cutoff
with a single-binary pair on 5CNA.

This audit uses archived inputs and isolated copies. SciPy/Qhull remains
the reference, the T-Ruxy mesh is opt-in and none of the review patches
are installed. The [static route](../topography_implementation_route.md)
continues with the synthetic shape controls. This is a performance study
of existing calculations, with no change to feature interpretation.

## Decisions in order

| Priority | Owner and experiment | Evidence needed for adoption |
| --- | --- | --- |
| 1 | TopoMT and T-Ruxy, qualify the wide power rows and then strict dominance bounds from [#13](https://git.uibcdf.org/MolI/truxy/issues/13). Keep the [planar sign](https://git.uibcdf.org/MolI/truxy/issues/16) as a separate factor. | On a fixed ordinary mesh, charge the full sweep for preparation, fallback, transfers, DFND and public output. Repeat in alternating order. |
| 2 | TopoMT, review the prepared anchor, grouped reports and split-cell series in dependency order under [#201](https://git.uibcdf.org/MolI/topomt/issues/201). | Validate all scalar and batch reports, failures, equality cases, attribution and bounded lifetime. The largest savings on repeated requests already come from avoiding repeated work. |
| 3 | TopoMT, independently check T-Ruxy's [compact result](#provider-pilot-for-19) for exact planes and power centers on prescribed tetrahedra under [#19](https://git.uibcdf.org/MolI/truxy/issues/19). | Charge the conversion of integer rows and extra memory. Compare a single radius and reuse on three radii. Stop if the whole operation fails to improve. |
| 4 | TopoMT, test certified short lists in the section partition under [#179](https://git.uibcdf.org/MolI/topomt/issues/179). | First check every ordered polygon, then whole sections, bypasses, opening assignments and bounded chamber volumes. Propose a native batch only if exact vertex lookups become expensive. |
| 5 | Both teams, profile residual ring clipping and tetrahedron reconstruction after step 1. TopoMT can independently reduce eager record construction. | Separate owner selection, signs, intersections, canonicalization, graph assembly and materialization. Retain dry cells, failed decisions and source IDs. |

The [power-row replay](https://git.uibcdf.org/MolI/topomt/issues/198#issuecomment-18790)
reported 93.679 → 76.678 s for one SciPy 5CNA POC-1 pair with prepared
reprobes. The [subsequent bounds trial](https://git.uibcdf.org/MolI/topomt/issues/198#issuecomment-19193)
reported 77.053 → 73.317 s across two pairs, starting with power rows.
The [sign trial](https://git.uibcdf.org/MolI/topomt/issues/198#issuecomment-18576)
and [native clipping profile](https://git.uibcdf.org/MolI/topomt/issues/198#issuecomment-16534)
use different builds. These are collaborators' measurements. Their savings
cannot be added to each other or to the clocks below. The
[candidate cache](https://git.uibcdf.org/MolI/truxy/issues/15) remains a
low priority given 106.32 → 105.32 s at an extra 68.16 MiB on a sweep.

## What the user waits for

The [eight-patch measurement](../evidence/truxy_consumer_audit_2026_12_27.json)
uses 5CNA, 7,830 atoms, seven atomic radii, 51,985 tetrahedra, a 0.14 nm
probe, strict `shared_faces`, `dry_adjacency='face'` and `min_size=0`.
It measures preparing the input and network, `get_topography` and
`_topography_from_dfnd_result`. Subsequent queries use that capture.
The [ten-patch replay](../evidence/truxy_split_audit_2026_12_27.json)
adds the two split-cell changes and two extra internal clocks. Both keep
the mesh and Rust clipper fixed. The three rows below are disjoint.

| Wall time in seconds | Eight patches | Ten patches |
| --- | ---: | ---: |
| Input, mesh and initial DFN geometry | 10.383 | 12.137 |
| Strict DFND query and assembly | 48.141 | 52.307 |
| Public projection | 2.569 | 3.142 |

These are two single constructions on a shared machine. The instrumentation,
load and elapsed times differ. Use the measurements to locate costs.
They do not estimate a change in construction speed. The following clocks
are **nested**, with the eight-patch run as the reference.

| Operation | Seconds | Interpretation |
| --- | ---: | --- |
| Input preparation | 1.603 | Molecular input and mapped atom arrays |
| [Initial geometry](../../topomt/dfnd/graph.py) | 8.768 | Includes triangulation, face and edge tables (0.341 and 0.491), residence (3.360), gates (1.080), intrusion (0.788) and solvent estimates (0.757) |
| [Region graph](../../topomt/dfnd/region_graph.py) | 34.116 | Includes 31.261 in cell partitions and 1.200 in boundary faces |
| [Plane construction and region planning](../../topomt/dfnd/core/probe_regions.py) | 1.425 and 3.861 | Both are inside the partition clock. The rules account for every cell. |
| [Support construction](../../topomt/dfnd/core/_native_clipping.py) | 23.654 | 2,662 edges (3.313), 16,972 faces (15.276), 1,002 tetrahedra (5.064). Includes Python calls, site selection and exact clipping. |
| Tetrahedron and face records | 7.311 | Eager dictionaries, indices, flags and scalar copies in `_build_tetrahedron_and_face_records` |
| Dry components | 1.183 | Keep the ordered structural edges and complete cell evidence |

In particular the 15.276 s face clock includes preparing supports and
rejecting covered ones. A faster dot product can affect only part of it.
For the records, try compact immutable columns and measure first access,
`to_records()` and saved readback as well as graph creation. Deferring the
entire cost to the first normal reader would be a poor trade. The current
receiver must still expose the full tetrahedron and face records.

### An exact calculation worth sharing

Of 51,985 cells, 45,029 take `power_bound`, 5,611 `visible_faces`,
343 `star` and 1,002 `spatial`. The first rule saves expensive clipping
and still contributes structural dry evidence. In the ten-patch run,
`planes` took 1.451 s. Within 4.280 s of `region_plan`, 51,985 calls to
`_center_numerators` took 2.405 s and 6,956 lower-power lookups took
1.014 s. The direct plane and center budget is about 3.86 s in that run.

For a displacement `d = xj − x0`, center `q` and probe radius `r`, solve
`2 d · (q − x0) = |d|² + (R0 + r)² − (Rj + r)²`. The quadratic terms in
`r` cancel. Orientation, face planes and cofactors are fixed and the right
side is affine in the probe radius **on a common exact scale**. Independently
constructed atlases can have different integer scales. Rescale exactly or
rebuild before reuse. The common power and visibility decisions can change.

T-Ruxy could return outward planes and homogeneous centers `(N,D)` with
`D > 0`, or exact signs with access to the full rows on demand. Preserve
input row and opposite-vertex slot order, flat flags and any atom remapping.
The largest magnitude in each unreduced center tuple took 128–255 bits
in 51,709 cells and more than 255 in 276. These widths describe the returned
integers on this lattice. They neither bound the intermediates nor describe
the 129–132 bit candidate cutoffs in #13. Require checked arithmetic with
arbitrary-precision recovery or an explicit return to the exact reference.

TopoMT still evaluates `P = |N − D x0|² − D² (R0 + r)²`, rejecting `P ≤ 0`.
For `h = n · N − D b > 0` on plane `n · x = b` the second rejection uses
`h² ≥ P |n|²`. Retain the strict intruder test, including exact tangencies,
against all relevant atoms. Only TopoMT decides the local rule, resolves
regions and creates links. A four-site calculation alone cannot do that.

### Provider pilot for #19

The 27 December [T-Ruxy report](https://git.uibcdf.org/MolI/truxy/issues/19#issuecomment-20025)
and [TopoMT handoff](https://git.uibcdf.org/MolI/topomt/issues/198#issuecomment-20029)
support testing exact signs first and requesting full rows only when
needed. On 5CNA at 0.14 nm this materialized 6,956 of 51,985 rows.
Planning and incidence assembly fell from 5.210 to 3.202 s. The two
comparisons of whole queries gave 45.206 to 44.719 s and 44.006 to
41.289 s. On 2PK4 the whole query took 2.902 and 2.674 s respectively.
These are provider measurements under variable load. The three-radius
reuse comparison covered geometry alone.

Use `/fast_data_2/MolI/topomt/local_data/benchlab/truxy-centers-2026-12-27/RECEIVING.md`
(SHA-256 `6131717dd33750e34ccb180f9943862e8fbe4824c91b310da77356e2efbc36a5`).
T-Ruxy owns the bundle through independent review. The offline recipe
starts at `e10fc89b` with patches. Keep the archived clipper fixed
and check the 170,313 cell/radius comparisons, 52 captures, ordered
dry rows and 153 attributed reports before combining this change
with other optimizations. Independent TopoMT acceptance is pending.

## Repeated reads on a captured graph

The earlier [reprobe trial](https://git.uibcdf.org/MolI/topomt/issues/201#issuecomment-17910)
includes new graph cuts. The [grouped request](https://git.uibcdf.org/MolI/topomt/issues/201#issuecomment-19357)
reads an existing cut. We replayed 123 region and 30 opening witnesses
in their original order, including duplicates, twice per isolated tree.
There were 137 positions, 272 cell incidences, 199 patch memberships,
93 enclosed and 60 open readings. Of 418 split cells in the graph, 399
use visible faces and 19 need spatial supports.

| Per 153 reports | Eight patches | Ten patches |
| --- | ---: | ---: |
| Wall seconds for each request | 6.698, 6.808 | 5.705, 5.580 |
| CPU seconds for each request | 6.100, 6.112 | 4.891, 4.942 |
| Edge / face / volume builds | 0 / 3 / 46 | 26 / 70 / 2 |
| Seconds in support construction | 2.189, 2.155 | 0.690, 0.668 |
| Seconds in native support location | 0.043, 0.037 | 0.033, 0.022 |

The first approach constructed 44 full supports that graph assembly had
avoided through visible-face projection. Caching the existing volumes
would miss all 44. The two extra patches verify the projection and witness
mapping before reuse, with a full spatial fallback. They replace those
volumes with lower-dimensional supports. All 98 resulting support keys
had already appeared during graph construction. Even perfect retention
of the needed supports could save only about 0.7 s in this lookup clock.
Measure retained bytes before extending the lifetime of any atlas.

The two trees agree on input arrays, raw graph, all 14 signature fields,
cut, records, reports, intervals, memberships and attribution. The raw
digest preserves list order, including 93,028 dry edges. The separate
normalized edge signature sorts them. Reading preserves the capture. The
[collaborators' six-run comparison](https://git.uibcdf.org/MolI/topomt/issues/201#issuecomment-19416)
reported medians of 6.071, 4.905 and 4.528 s for the original grouped
lookup, the projected lookup, and projection with the optional power rows
and bounds. Their separate 3,408-point check covered all split cells.
Our local comparison covers the 153 reports with the archived clipper.

## A short list for exact sections

The [section implementation](../../topomt/dfnd/core/section_partition.py)
sorts all competitors for each requested owner, then clips the hull until
the cell disappears or the list ends. At 7,830 owners a full sorted pass
would consider 61,301,070 ordered pairs. The
[experiment](../../devtools/benchlab/truxy_section_audit.py) tests a smaller
question. Can a short proposal recover each selected cell exactly?

1. Start from the same bounded hull. Test ordinary SciPy neighbors, weighted
   T-Ruxy neighbors, and a prefix of at most 16 competitors. The prefix
   contains the closest sites in a closed ball of radius `atlas._bin_width`.
   Resolve equal distances in original site order. Every omitted site sorts
   after this prefix. The ball and the limit control work only.
2. Clip with the initial sites. At every provisional vertex, query all
   sites of strictly lower power than the owner through the existing
   `AtomFrame.lower_power_sites`. If the cell is empty it stays empty.
3. For fixed owner `i`, the power difference `πj(x) − πi(x)` is affine.
   If it is nonnegative at every vertex it is nonnegative on the entire
   provisional polytope and any subset left by further cuts. Hence a
   single union of violated constraints suffices. Include exact contacts
   in the closed geometry. Resume in reference order for a prefix or
   restart with the sorted union for arbitrary hints. Keep the original
   strictly positive free-power test.
4. Check surviving owners and whole oriented rings, allowing face
   permutation and a cyclic change of start only in the geometry comparison.
   Separately require literal ordered equality for the prefix. The study
   requires distinct centers. Keep the existing coincident-center
   reduction and test its source identities before extending the scope.

The [cell receipt](../evidence/truxy_section_audit_2026_12_27.json) gives
one exhaustive reference and two passes in reversed proposal order, in
seconds. Hull and initial native frame preparation are outside the cell
clocks. The two synthetic arms come from the
[staggered-window controls](../../devtools/benchlab/staggered_window.py).

| Control | Probe in nm | Owners tested / active | Exhaustive | Prefix, two passes | Owners needing extra cuts |
| --- | ---: | ---: | ---: | ---: | ---: |
| separated_gates | 0.14 | 6 / 6 | 0.00272 | 0.00386, 0.00218 | 6 |
| contracting | 0.09375 | 177 / 81 | 0.3235 | 0.1266, 0.1135 | 18 |
| reopening | 0.09375 | 177 / 85 | 0.3170 | 0.1138, 0.1251 | 18 |
| 5CNA subset | 0.14 | 13 / 10 | 3.3285 | 0.0719, 0.0745 | 8 |

All 373 tested owners agree in literal ring order with the prefix.
The small control has no clear speed advantage. In 5CNA the first site
of each radius and the six coordinate extrema deliberately sample varied
geometries. They do not estimate the average over all atoms. The prefix
used 188 initial constraints and recovered another 111 at 243 provisional
vertices. Exact lookups cost 0.0094–0.0099 s. The hull cost 3.215 s
and the first native frame 0.032 s. Including those preparations brings
the two scopes to about 6.54 s and 3.32 s respectively, before section
analysis. Reusing a verified hull across related requests deserves a trial.

Ordinary neighbors missed 60 constraints on four 5CNA owners. Weighted
neighbors needed no extra constraints in this subset, but every exact
expanded weight was rounded for binary64 input. Building the weighted
proposal and extracting its edges cost another 0.745 s before the
0.066 s cell pass. Both neighbor schemes preserved oriented geometry
and changed literal order on one owner. For both synthetic arms the
strict weighted call reported `exact_power_tie`. Avoid perturbing a tied
input or discarding a hidden site on the strength of a hint. The complete
section and chamber workflow still needs its own paired test against the
[128 sections and four chambers](https://git.uibcdf.org/MolI/topomt/issues/179#issuecomment-19344).

## What else belongs at the interface

| Consumer | Candidate and limit |
| --- | --- |
| [Ordinary mesh](../../topomt/delaunay_mesh.py) and [seams](../../topomt/dfnd/core/mesh_seams.py) | Reuse validated oriented cells, reciprocal slots, faces and edges. Keep first-appearance IDs and input mapping. A final cospherical label diagnoses a subdivision choice. Positive-area overlays, dry neighbors and wet transit need separate checks. |
| [Anchor lookup](../../topomt/dfnd/_anchor.py) | `locate_incident` is useful for representable queries with all incident slots and exact zero masks. Preserve rational witnesses, including non-dyadic points. Rounding can change boundary membership. Recheck necessity after projection and reuse. |
| [Route clearance](../../topomt/dfnd/feature_route_clearance.py), [axial sites](../../topomt/dfnd/feature_axial_throat.py) and [profiles](../../topomt/dfnd/route_profile.py) | Batch repeated anchor checks first. Profile `_segment_sites` across route lengths and radius mixtures. A later conservative segment index must retain every possible minimum, tie and envelope switch along the entire segment. A nearest atom at the endpoints is insufficient. |
| [Region volumes](../../topomt/dfnd/core/region_volume.py), [walls](../../topomt/dfnd/core/region_walls.py), [body reach](../../topomt/dfnd/core/body_sweep.py) and [poses](../../topomt/dfnd/core/pose_geometry.py) | Look for repeated exact halfspace intersections and bounding-box queries with identical geometry. Preserve owner labels, interval bounds, partial reach and source atom roles. Profile before proposing an API. |
| [Weighted mesh](../../topomt/weighted_delaunay_mesh.py) | Review hidden sites, degeneracies and weight representation as a separate consumer. Ordinary DFND uses the same substrate across probe radii. |
| Graph analysis and public readback | Component identity, dry membership, opening policy, bottom-up trees, walks, classification, physicochemistry and attribution stay in TopoMT. A geometric primitive must not choose a topographic feature. |

Use immutable, request-scoped state. Bind reuse to the source arrays,
atom order and selection, coordinate scale, mesh identity, tie policy and
backend. Revalidate radii, probe, support ownership, ordered witnesses and
query policy before reusing dependent state. Keep mutable components and
labels local to a cut. Measure memory retained after a sequence. Static
receiving leaves GPU, incremental molecular dynamics and global caches
outside the present decision.

## Reproduction and acceptance

Ixtlilton, `MolI_dev@3.14`, Python 3.14.10, one idle-priority logical
CPU, one numerical thread, one worker, 3 GiB address-space limit. The
two isolated processes peaked at 1,590,816 and 1,594,596 KiB, including
checks and fingerprinting. The section process peaked at 403,532 KiB.
The clocks are inclusive wall times unless marked CPU. The partition
timer advances the iterator without charging downstream consumption.

* TopoMT base `eae1a7b522b482054d056ca979997c3b6f43086e`. The
  [first meter](https://git.uibcdf.org/MolI/topomt/src/commit/81b96fef1a633c8827c48cdb72a1c8f383b1d7f7/devtools/benchlab/truxy_consumer_audit.py)
  recorded the eight patches. The [extended meter](../../devtools/benchlab/truxy_consumer_audit.py)
  counts edges and measures center widths. The section driver is at
  `5b59a3d6`. Each receipt identifies its driver by SHA-256.
* T-Ruxy editable checkout `c1fb5d5b12abbe763a4efc482548f7d3fb720a8d`
  was clean. `truxy.provider_info()` identified `trux` 0.1.0, native SHA-256
  `ea659759ac95fde32b956ce48c384f601c42a87a848edbda86aaeca711cb5774`.
  Only the section hint experiment calls this provider. The checkout
  revision alone cannot identify the binary.
* Both construction runs and the section lookup use TopoMT's ABI 1
  archived Rust clipper, Cargo `t-rux` at `0aedd055`, SHA-256
  `bd106459736d2601d744467c0a737f5cb74729bab27a69870ebac8300757e1fc`.
  The [input preparer](../../devtools/benchlab/trux_receiving.py) identifies
  the archived 5CNA PDB. Captures check its digest and ordered input arrays.

Use fresh managed scratch outside the checkout. The shared root is
`/fast_data_2/MolI/topomt/local_data/benchlab/`. Check each `SHA256SUMS`
file against the following digest, then check its contents before running
any of the reviewed sources.

| Shared directory | SHA-256 of manifest |
| --- | --- |
| `truxy-anchor-reuse-2026-12-27` | `48d0759dafe768528d7c849c1c8b51b17d7ed87bcd3daa1298170dddbddf26a6` |
| `truxy-channel-sections-2026-12-27` | `61d58f372da948ff2b12e852987a495224336b9b24cf783ce75ecd5f6c20265f` |
| `truxy-5cna-access-2026-12-27` | `f6860b584db53e984c89f92ad222e51020e3252820eab1ef8f8983c2397d62ac` |
| `truxy-multi-region-2026-12-27` | `972a8af128400c1fb73e06d192c6d7f6f551b41ef3ac90b90737a7b4cb9e7a54` |

From the TopoMT root set `work` to a fresh scratch directory and `cpu`
to a checked idle logical CPU. Run sequentially with the local resource
policy and monitor each process. The access bundle's `sources` mode
reconstructs the six channel patches followed by `01-axis` and
`02-patches`. The second copy adds `01-visible` then `02-reuse`.

```bash
set -euo pipefail
root=$PWD
shared=/fast_data_2/MolI/topomt/local_data/benchlab
multi=$shared/truxy-multi-region-2026-12-27
meter=devtools/benchlab/truxy_consumer_audit.py
clip=$shared/dfnd-single-worker-support-batches-2026-12-22/clipper/_dfn_clip.so
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 RAYON_NUM_THREADS=1 PYUNITWIZARD_PINT_CACHE=off
run=(prlimit --as=3221225472 --cpu=300:310 timeout 570s nice -n 19 chrt --idle 0 taskset -c "$cpu")
export TMPDIR="$work" NUMBA_CACHE_DIR="$work/numba" MPLCONFIGDIR="$work/mpl"
bash "$shared/truxy-5cna-access-2026-12-27/replay.sh" "$root" "$work/source" sources
cp -r "$work/source/grouped" "$work/reuse"
git show "81b96fef:$meter" > "$work/source/grouped/truxy_consumer_audit.py"
git show "7880cdd5:$meter" > "$work/reuse/truxy_consumer_audit.py"
(
  cd "$work/reuse/review/newest"
  git apply --no-index "$multi/01-visible.patch"
  git apply --no-index "$multi/02-reuse.patch"
  cd "$work"
  grep '  reuse/' "$multi/expected.sha256" | sha256sum -c -
)
for variant in source/grouped reuse
do
  (
    cd "$work/$variant"
    PYTHONPATH="$PWD/review/newest" "${run[@]}" python -B truxy_consumer_audit.py > measured.json
  )
done
"${run[@]}" python -B -m devtools.benchlab.truxy_section_audit "$clip" "$work/cells.json"
```

For a production decision, repeat with a fixed mesh within each pair,
then compare the two mesh providers separately. Use 2PK4 and 5CNA at
0.14, 0.15 and 0.16 nm and `separated_gates` at 0.14, 0.141 and
0.142 nm. Exercise symbolic order changes, exact equalities, wide integer
fallback, remapped atoms, contacts across seams and stale or unresolved
anchors. Require the stored raw and normalized controls, all dry rows,
wet links, ordered supports, attributed results and readback. If a valid
tie changes the substrate, use the [receiving contract](trux_receiving_contract.md)
to separate triangulation differences from physical disagreements.
Preserve independent validator checks. Timing agreement cannot qualify
the scientific model.

### Audit checks

The two [meter](../../devtools/tests/test_truxy_consumer_audit.py) and
[section](../../devtools/tests/test_truxy_section_audit.py) test files,
anchor and index checks, provider, clipper recipe, receiving and public
section tests passed together (45 tests). The reporting and comparative
checks passed separately (17 tests, offline). The recorded trees and
drivers matched a fresh reconstruction using the commands above.
Repository Ruff checks, formatting, the bounded Topography mypy check
and mypy on all four audit files passed. This incremental audit leaves
the full suite, remote CI and release qualification for their checkpoints.
