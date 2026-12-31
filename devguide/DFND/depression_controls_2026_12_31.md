# Four one-mouth depressions and their physical walls

31 December 2026 · [#178](https://git.uibcdf.org/MolI/topomt/issues/178)
· [#179](https://git.uibcdf.org/MolI/topomt/issues/179)
· [#38](https://git.uibcdf.org/MolI/topomt/issues/38)

The [reserved questions](static_projection_gates.md#reserved-depression-controls)
concern shape, escape and the identity of a lower well. These systems
separate those questions. DFND returns one `Pocket` and one `Mouth`
on each 1.4 Å capture. No trapped interior survives at any larger
probe in these fixed center hulls. A long trench, two radial cuts and
a well whose lower part is inaccessible all satisfy these observations.
A name based only on one opening or an escaping center would discard
that distinction. Keep the current public classification and the
measurements separate pending a decision on whole-feature support.

## Ten deliveries in this increment

These checks advance the [static route](../topography_implementation_route.md#ten-milestones-for-the-static-handoff).
The molecular comparison and fragment-occupation studies remain downstream.

| Work | Evidence and decision |
| --- | --- |
| 1. [Funnel](../../docs/content/benchlab/synthetic/surface_funnel/index.md) | Pass for the axial route and first contacts. The apparent taper widens by 0.03421 Å between two stations. |
| 2. [Deep cone](../../docs/content/benchlab/synthetic/surface_cleft/index.md) | Pass for a 12.32914 Å depth, a tied bottom contact and matching widths along x and y. Whole-feature `Cleft` remains unresolved. |
| 3. [Bowl and well](../../docs/content/benchlab/synthetic/pathological_pocket_in_pocket/index.md) | Pass for complete lower exclusion at 1.4 Å and a path to z = 6 Å at 0.8 Å. |
| 4. [Trench](../../docs/content/benchlab/synthetic/surface_groove/index.md) | Pass for the matched widths and access. The 6.15-fold directional contrast at half depth agrees with the independent longitudinal route. Avoid adopting that ratio as a classifier. |
| 5. [Folded aperture](fold_section_protocol.md#continuous-transverse-widths) | Both width series pass through twice the previous inset. The global course is unresolved. |
| 6. Subpocket extent | Pass for the competing-cut control below. A unique lower child remains unresolved. |
| 7. Boundary atoms | Pass for complete parent role readback, checked against all independent first contacts. Child chemistry and missing polarities are outside this panel. |
| 8. Dry support | Pass for the full-dimensional complement, face graphs, positive-area extensions and unchanged wet geometry below. This comparison does not establish a convex relief or a molecular interface. |
| 9. [T-Ruxy](truxy_factor_review_2026_12_31.md#fresh-process-replay) | Pass for archived and fresh isolated checks with #13 fixed. Keep #19 and #16 separate. |
| 10. [Installed replay](#installed-replay) | Pass on Linux and Python 3.14 for the four PDBs under two dry policies and the smaller-probe partition. Wider packaging qualification remains open. |

## Independent geometry

Each [source profile](../evidence/synthetic_source_profiles_v1.json)
binds the ordered PDB bytes, atom radii and initial probe. Treat
decimal coordinates and radii as exact rationals in nm. Repeat with
the exact ratios represented by the binary64 values entering DFND,
including unit conversion. Require equality of the received model and
the reconstructed input. Compare wall identities, ties, width ordering
and the escape verdict across representations. Keep both sets of bounds.

The [section proof](../../devtools/benchlab/depression_sections.py)
uses the supplied central line only in validation. The standard strict
query receives the PDB without this line or the reference sections.
All eight box corners are sites on the regular lattices. For displaced
sites, Qhull proposes boundary triangles. Accept a line endpoint only
if exact barycentric coordinates place it in a triangle and its plane
supports every input atom on one side. Convexity then gives the whole
hull interval between opposite witnesses. Failure to find them with
these proposals would leave the section unresolved.

Intersect each ray with every expanded sphere and the hull interval.
Verify the first event, retain ties and check continuous free segments.
Take one, two and three quarters of the **lower** axial depth bound.
For a limiting site above a station, check one more step of 1/32 of
that bound. Claim widening only when the entire new width interval
lies above the previous one. Absence of a reversal in these tests
leaves monotonicity unresolved.

### Why the escape test covers all larger probes

The proof applies to uniform radii and strict center clearance. An
interior region with no access to the exterior has a maximum of
clearance above the probe threshold. Its closure is compact. An
admissible maximizer on the hull would give an open exit. At an
interior maximum the nearest sites must surround the point in three
dimensions. Otherwise a weakly separating direction increases
every tied distance, and the other sites stay farther for a short
enough step.

The [integer cover](../../devtools/benchlab/escape_cover.py) extends
over the center bounding box. It discards cells covered by an
expanded atom, cells with fewer than four possible nearest sites,
and cells with a separating direction. A candidate site's lower
distance bound may discard it only if strictly above a common upper
bound. The [residual check](../../devtools/benchlab/depression_maxima.py)
keeps all remaining site sets. Any full-dimensional surrounding tie
includes four affinely independent sites. Enumerate their exact
power centers, then recompute nearest distances and enclosure against
the entire source. A surviving tie surrounds its own center inside
the atom hull. Reaching the work limit leaves the question unresolved.

For a positive control let D be the tied distance and δ the inradius
about that center of the nearest sites' convex hull. For each unit
direction some tied site's projection is at least δ. At distance
δ along that ray the squared distance to this site is at most
D² − δ². Thus expanded radii with D² − δ² ≤ R² < D² can isolate the
center. The [tests](../../devtools/tests/test_depression_sections.py)
include the regular tetrahedron, a cospherical cube with eight tied
sites, a non-enclosing set and explicit budget exhaustion.

| Source | Boxes, decimal / received | Residual boxes | Four-site combinations tested | Remaining maxima above base |
| --- | ---: | ---: | ---: | ---: |
| Funnel | 6,889 / 6,889 | 32 / 32 | 1,675 / 1,675 | 0 / 0 |
| Deeper cone | 22,025 / 21,473 | 1,614 / 1,534 | 1,328 / 1,580 | 0 / 0 |
| Displaced well | 6,465 / 6,465 | 0 / 0 | 0 / 0 | 0 / 0 |
| Trench | 6,185 / 6,321 | 0 / 0 | 0 / 0 | 0 / 0 |

Combination counts include singular quadruples and repetitions across
different candidate sets. An empty list after complete enumeration
excludes trapping from the base radius upwards, even at unsampled
radii. This leaves the number of open components, complete aperture
partition and volume of the three new inputs without global independent
certificates. The [earlier trench study](../../docs/content/benchlab/synthetic/surface_groove/index.md)
has separate evidence for component and opening counts.

### Competing extents in the lower well

The [second probe](../../devtools/benchlab/nested_well.py) resolves
a visibility question hidden by the nominal construction. At 1.4 Å,
5,017 dyadic boxes including internal nodes give 4,390 covered leaves
in the complete bounding slab up to z = 10 Å. At 0.8 Å the segment
from the roof to z = 6 Å at x = y = 0 clears every atom. Cuts at
z = 10 and 9 Å each have one portal, two parts and all exterior
incidence on the upper side. Both lower parts contain the station.
A cube of side 0.2 Å centered at z = 9.5 Å on the free line lies
between the cuts. Six axial offsets of 0.3 Å enclose this cube in a
hull-inscribed octahedron. Exact clamped distance to each atom
certifies clearance throughout. The two prospective lower extents
therefore differ by at least 0.008 Å³. The public partitions supply
the separation and incidence measurements. The independent cube
certifies a positive difference. A separator alone cannot choose
the subpocket boundary.

## Atoms and dry connectivity

[Replay the strict query](../../devtools/benchlab/depression_replay.py)
with one worker, SciPy/Qhull, the stock Rust backend, `shared_faces`
and `min_size=0`. The first-contact sites from the reference lines
all occur among contactable atoms. The support, wall and contactable
sets survive a trusted local save and reload. Wall and contactable
sets coincide here. A finite collection of first contacts is only
a lower check on that set.

| Source | Wet local regions | Support | Wall | Wall outside support | Support outside wall | Dry cells | Face edges | Extra area pairs | Groups, face → area |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Funnel | 25 | 19 | 33 | 14 | 0 | 2,149 | 3,149 | 1,588 | 19 → 1 |
| Deeper cone | 56 | 36 | 105 | 69 | 0 | 7,146 | 10,928 | 5,265 | 24 → 1 |
| Displaced well | 64 | 37 | 52 | 21 | 6 | 2,748 | 5,410 | 0 | 1 → 1 |
| Trench | 64 | 41 | 60 | 19 | 0 | 675 | 934 | 395 | 9 → 1 |

Reconstruct dry ownership from every nonflat cell without a region.
Compare the exact set of face pairs generated by common triples,
including connectivity and atom support per component. For the
positive-area extension require all those links. Verify every
additional polygon has the reported positive squared area, lies
inside both incident tetrahedra and has opposite supporting faces.
The [groove pair count](../../docs/content/benchlab/synthetic/surface_groove/passage_banks.md)
of 164 restricts the 395 extra pairs to different face components.
This check validates reported additions. Independent completeness
of every possible overlap is a separate question.

The installed replay compares all wet nodes, patches, seams,
components and openings. Only `component_key` and `external_link_key`
depend on the query identity in these tables. Compare the full keys
within the same policy, and remove only those two fields for the
cross-policy comparison. All four panels preserve the wet result.

## Installed replay

The [receipt](../evidence/depression_install_2026_12_31.json) binds
the [driver](../../devtools/benchlab/depression_install.py) to
TopoMT `2323e3122162c3d03a17305e849d22a38345e392` and the stock companion.
The source edits since that revision affect development tools,
study pages, tests and catalogue prose. The production Python and
Rust code and all PDBs match the tested revision.

| Artifact | SHA-256 |
| --- | --- |
| TopoMT 0.5.0+1379.g2323e312 | `6ff4a4b4fbdb5231f9992a1275bf34fc3b107c02b90496b0039e02f3a8adbb09` |
| topomt-dfnd-rust 0.1.0 wheel | `041c3a7cf18ba5e6d436943dd99ab659c3a8c8cfd2429cc67dcfec1f7d4c8af9` |
| Loaded stock extension | `28c2fcd34a28c642ea767efbfee50f4c8fa9db9e2ecd58b0c31be8f73fd8c930` |

The initial offline pip wheel attempt in a disposable checkout
reproduced the [known version mismatch](../pending_proposals/track_python_matrix_evidence.md#clean-source-and-generated-versions-on-27-december-2026).
Metadata generation changed the tracked version file, adding
`.dirty` to the subsequent wheel version. Reject that artifact.
In another clean local clone, the source module reported
`0.5.0+590.g8567b85.dirty`, the shared distribution reported
`0.5.0+581.gf36d4bc.dirty` and Git reported `0.5.0+1379.g2323e312`.
Use the declared versioningit 2.3.0 from the local Conda cache for
a single setuptools build hook. The fresh installed module, metadata,
wheel and Git version agreed. The shared environment stayed unchanged.
This focused check leaves the standard pip build and release gate open
under [#74](https://git.uibcdf.org/MolI/topomt/issues/74).

Use separate scratch paths for source, output wheels and installation.
On Ixtlilton use one numerical thread, a 3 GiB address space cap and
the existing development environment. From the study checkout
run each source case separately. Use `reference_v1.json` for the new
cases and `sections_v1.json` for the trench.

```bash
case=surface_funnel
python -m devtools.benchlab.depression_replay "$case" "$out/$case.json" --backend rust
cmp "$out/$case.json" "docs/content/benchlab/synthetic/$case/reference_v1.json"
python -m devtools.benchlab.nested_well > "$out/small.json"
cmp "$out/small.json" docs/content/benchlab/synthetic/pathological_pocket_in_pocket/smaller_probe_v1.json
```

Set `root` to the study checkout and `clean` to a clean copy of
the recorded package revision. Use absolute paths. Put only the
matching stock companion wheel into `wheels` before the build.

```bash
(cd "$clean" && PYTHONPATH="$versioningit_site" python -c 'import setuptools.build_meta as b, sys; print(b.build_wheel(sys.argv[1]))' "$wheels")
python -m pip install --no-index --no-deps --no-compile --target "$target" "$wheels"/*.whl
(cd "$out" && PYTHONPATH="$target:$root" python -m devtools.benchlab.depression_install "$case" "$target")
```

Use the same command separately for `surface_cleft`,
`pathological_pocket_in_pocket` and `surface_groove`. The driver
rejects any package, extension or PDB outside the target and verifies
all 73 PDB digests. It compares the two dry policies and saved graphs,
rechecks the funnel atoms and repeats the smaller-probe partitions.

| Case | Source study (s) | Source peak KiB | Installed checks (s) | Installed peak KiB |
| --- | ---: | ---: | ---: | ---: |
| Funnel | 24.41 | 375,232 | 17.33 | 467,396 |
| Deeper cone | 170.33 | 590,244 | 34.61 | 854,696 |
| Displaced well | 161.71 | 390,020 | 31.97 | 496,284 |
| Trench | 30.56 | 318,676 | 7.44 | 345,960 |

The workloads differ. Source runs include independent proofs and
full atom reports before and after reload. The smaller-probe
source extension took 29.83 s and 331,192 KiB separately. Installed
checks verify both graph policies using the frozen references. None
of these times estimates a typical detection call.
