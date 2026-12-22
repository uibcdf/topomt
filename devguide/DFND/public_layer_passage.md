# Inspect passage across a noncoplanar wall from Topography

**21 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179)
and [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**

`get_feature_layer_passage` evaluates chosen basin anchors from one
registered strict wet feature. Use the original structure, probe and mesh.
The inputs are parallel layers defined by their anchors, a normal, an
optional common lower plane and optional named transverse separators.
The [reader's example](../../docs/content/user/reading_topography.md#can-the-probe-pass-through-a-cut-in-a-noncoplanar-wall)
shows how to reproduce a closure inside one plane and a passage in the
capped volume.

The method clips the atomic-center hull exactly and partitions the
strictly free probe centers on each section. A separator intersects the
section in a chord. Retain a rational witness in each free piece of
that chord and report the anchors in the same sectional component.
A gap confirms communication across the named wall when it belongs
to the same free section as anchors on both sides. The cap uses clipped
power cells with the same strict exclusion, including tangencies.
The cells above the common lower bound are built once per call.
Sectional partitions and cap partitions describe the supplied anchors.
The original finite graph provides separate paths between section
groups, including support crossings and source opening identities.

| Control | Independently prescribed check | Public result |
| --- | --- | --- |
| [Raised wall](raised_wall_pass.md) | Caps below the first, between the two, and above the second pass. | 0, 1 and 2 free gaps. The first sampled connection is between 2.81250 and 2.96875 Å, enclosing the independent northern wall event. At the highest sample both gaps connect the basins. |
| [Inclined overhang](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/inclined_overhang.md) | Five registered planes and two diagnostic heights for each lean. | Both leans show a one-sided gap at 2.929688 Å. At 3.0078125 Å the gentler case separates in the section and connects in the cap. The steeper case connects in both. The higher 3.046875 Å section is open for both leans. |
| [Paired overhangs](oblique_separator.md#two-equally-ranked-physical-walls) | Two equally ranked separators with simultaneous opening and closure. | Both supplied separators remain inspectable. Their closed section has three anchor groups. The lower volume connects all three. |
| [Staggered overhangs](oblique_separator.md#staggered-openings-and-a-path-that-changes-height) | Pairwise certificates on seven thin slabs and on the cap through 3.046875 Å. | The west and east passage records preserve their different joining heights. At the cap height the full section has three groups, while the cap connects all three. |
| [Changing footprint](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/switching_footprint.md) | Five thin slabs, including the level where the separator hits a hull edge. | The section memberships match the references, and the reported gaps are on the yawed and inclined separator on both sides of the switch. |

The [public regression panel](../../tests/test_feature_layer_passage.py)
compares these observed states with the independent references. The
captured wet graph, dry graph, opening ownership and registered records
are preserved. A bad anchor yields an unavailable layer with fit and hull
diagnostics. A separator along the hull alone has no interior chord.

## Cost on the declared controls

Ixtlilton, Xeon E5-2630 v4, MolI_dev@3.14, Python 3.14.10, SciPy/Qhull and one pinned CPU
with numerical library threads set to one. The isolated Rust companion
has SHA-256
`9b250c00b309b999c4c84cae6e409c9fcfd4875c00614ff8859fcc54676f1069`.
The two backends returned equal scientific results after excluding
attribution envelopes from comparison, including equal graph identities
and registry records. Each elapsed query is the median of three calls
on the already captured feature. Capture times include the strict mesh
and graph and were measured once per backend and case.

| Case | Atoms | Layers | Capture Python / Rust (ms) | Registration Python / Rust (ms) | Optional query Python / Rust (ms) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Raised | 17 | 3 | 126 / 63 | 1.3 / 1.3 | 33 / 33 |
| Inclined, gentler | 18 | 7 | 129 / 73 | 1.4 / 1.4 | 74 / 63 |
| Inclined, steeper | 18 | 7 | 124 / 74 | 1.3 / 1.0 | 74 / 57 |
| Paired | 18 | 5 | 112 / 81 | 1.1 / 1.3 | 69 / 56 |
| Staggered | 18 | 7 | 122 / 76 | 1.3 / 1.3 | 88 / 77 |
| Changing footprint | 11 | 5 | 86 / 66 | 1.1 / 1.0 | 33 / 29 |

The whole profiling process peaked at 182,620 KiB RSS including imports,
detection and all queries. These are small isolated controls. The query
runs on demand and currently builds the clipped power-cell support
when the caller asks for cap connectivity.

## Verification

The focused suite passed 65 tests, including the original wall and
section controls, the public layer query, the executable reader and
reporting. Ruff, targeted mypy and both development indexes passed.
The wheel built from `a8d93ad8686d9f1247ce79c469d56dbaf7ad59c8`
passed all 16 layer and reader tests from the installed package with
both strict backends. The wheel's three changed runtime modules match
the source. Its SHA-256 is
`84dd33c90a01e452998b0ece0858e39336f6682b6e268747e134047d47edb53e`.
The version suffix `.dirty` reflects the generated `topomt/_version.py`
in the isolated build. The build used the existing Versioningit 2.3.0
from the auxiliary development environment under its declared 2.x
build constraint.

The serial Sphinx build passed with warnings treated as errors.
The site checker inspected 549 pages and 240,276 local links from
the same source commit. Notebook execution was disabled in that
build. The public example ran separately in the focused and
installed-package tests. The full test suite and support matrix
belong to the regular qualification checkpoint.

## Stage 6 acceptance still to review

| Decision | Evidence and acceptance |
| --- | --- |
| Localize continuous-wall events | The sampled query qualifies cap connectivity and every supplied separator on these controls. Transfer a checked event window, source atoms and spatial bracket to a public result for raised, tilted and overhanging walls. Preserve competing candidates. General separator inference and geometric transfer require separate qualification. |
| Deliver localized structures | Keep supplied-layer results as evaluations. A localized wall saddle can become a motif under evidence of wall continuity and contact. For a separately registered chamber, throat or subpocket, agree on identity, boundaries and a supported relation before promotion. |
| Review confinement and passage names | The [review under #180](taxonomy_architecture_decision.md#evidence-for-the-catalogue-review) proposes retaining the whole-feature labels and exposing confinement by route and scale. Confirm the distinction between tube, pocket and open depression against the wall and escape controls. A threshold or catalogue change needs a maintainer decision and its own regression. |
| Close qualification | Run the affected replay and reader checks with an installed artifact. Keep the route volume-width follow-up under [the dry sweep record](slab_past_beach_results.md). |
