# Can the same probe center still reach the exterior?

**18 December 2026 · [Step 3](wet_feature_delivery.md#3-distinguish-opening-passage-and-confinement)
· [#178](https://git.uibcdf.org/MolI/topomt/issues/178) and
[#180](https://git.uibcdf.org/MolI/topomt/issues/180).** Start at
`755c9050`. Keep the [anchored escape study](../pending_proposals/dfnd_anchored_escape.md)
and frozen references independent of this public readout.

## Acceptance protocol

* Hold the position, atom identities, coordinates, radii, frame,
  hull and strict `shared_faces` policy fixed. Vary only the probe.
  Verify reuse of the mesh. Each sample needs the native owner,
  all incident regions and face patches, the reachable physical
  openings, the registered parent and any mouth IDs in that query.
  Test filter suppression separately. Keep both physical openings
  and fit independent of registration and names.
* Reproduce the [shell origin](../../docs/content/benchlab/synthetic/origin_access_brackets.md)
  and its independent full-precision bracket. The origin must be
  free with one opening at 1.4 Å, free and enclosed at 3 Å and
  excluded at 5 Å. Use the 66-atom selection and restore the original
  coordinates. Check the received one-binary64-step increase of the
  carbon radii and the position and opening identities. Repeat on
  the Python and Rust graph routes with one worker.
* A smaller open probe and a larger enclosed probe at the same point
  bracket escape. An excluded point alone cannot demonstrate closure.
  Keep an initially enclosed position distinct from a measured loss
  of access. Preserve unresolved samples, contact equality and points
  outside the hull. Reject contradictory sequences. Check the signed
  clearance against independent bounds at the same point.
* Follow the [six-atom gates](../../docs/content/benchlab/synthetic/separated_gates/index.md)
  through splitting. Test a change of public ID, a reporting filter,
  nonstandard units, optional credit and invalid inputs. Compare
  against the [well and groove](../../docs/content/benchlab/synthetic/blind_well_d6_r6/escape.md)
  at their archived positions and both [flask controls](../../docs/content/benchlab/synthetic/flask_neck_narrow/focused_reference_protocol.md)
  at their independently checked probe. Stop for discussion on a
  physical disagreement. No naming or promotion rule changes.
* Limit each check to one idle-priority CPU and one numerical thread,
  4 GiB address space, 120 CPU seconds and 135 elapsed seconds. Time
  the requests separately from molecular input and graph construction.

## Outcome

Use [`topography.get_probe_access_profile`](../../docs/content/dfnd/scale_and_dynamics.md#escape-from-one-fixed-position)
with a single position and an optional vector of probe radii. The
[reader example](../../docs/content/user/reading_topography.md#does-a-larger-probe-still-have-a-way-out)
executes against the thin tube. An explicit vector replaces the default
single sample. The retained network supplies the mesh and the original
query supplies all policies except radius. Rebuild the public registration
for each new query before reducing it to the selected point. Reuse the
capture only for an exact radius match after conversion to nm. Preserve
the original registry, including user changes to IDs.

The [implementation](../../topomt/dfnd/probe_access.py) checks that
the incident regions belong to the same connected component. Keep the
opening patches even when `min_size` hides the parent. Bind each
sample to its result key. Feature IDs may recur at successive cuts and
do not establish persistence. An opening without a registered mouth
still counts. Missing membership leaves the openings table null.

The signed fit limit uses rational coordinates and radii as received
in nm. Enclose each distance on the binary grid of step 2⁻¹⁹²,
subtract the corresponding atom radius and minimize the bounds
separately. Round outwards to binary64 only at the end. A fifth atom
outside the point's carrier can set this limit. The enclosed interval
starts at the smallest **observed** enclosed radius. It excludes the
lower clearance bound. The proof uses free-set nesting and depends on
correct strict connectivity at the starting sample. No exit radius is
inferred from overlap, contact or missing membership alone.

## Checks against the original cases

| Case | Observation and scope |
| --- | --- |
| [Opened shell](../../docs/content/benchlab/synthetic/shell_with_opening/index.md#how-long-does-the-center-stay-enclosed) | The five samples give open, open, enclosed, enclosed and excluded on both graph backends. The open samples reach the patch on source atoms 6, 7 and 8. The independent path and cover bracket escape within 0.005 Å on the original model. The reader's one-step larger carbon radii give the same endpoint decisions. |
| [Well and groove](../../docs/content/benchlab/synthetic/blind_well_d6_r6/escape.md) | From 1.4 to 2.2 Å the well axis point loses fit. Two other positions remain open in distinct components. The groove midpoint remains open. The separate whole-hull proof in the study establishes the wider no-trapping result. |
| [Flasks](../../docs/content/benchlab/synthetic/flask_neck_narrow/focused_reference_protocol.md) | At 1.4 Å the origin is enclosed in the narrow flask and open in the wide one. Two different geometries cannot bracket a radius change. |
| [Separated gates](../../docs/content/benchlab/synthetic/separated_gates/index.md) | Two centers share a percolating parent at 1 Å. At 1.4 Å each has two incident cells and one local patch, with different pocket parents. |
| [Thin tube](../../docs/content/benchlab/synthetic/thin_tube_r35/index.md) | The midpoint reaches both ends at 1.4 Å. At 1.7 Å it belongs to one of four voids. The fate of the other three needs their own positions. |

The shell origin has a conservative enclosed interval
`[0.20147446941252595, 0.41680624637481584)` nm on the received
model. The corresponding tube result is
`[0.16999999999999998, 0.1799290828407018)` nm. These intervals
describe the specified point. They give neither a component volume
nor the exact bottleneck.

## Reproduction and next decision

The [tests](../../tests/test_probe_access_profile.py) load the archived
models and positions. In a single timed call per case on Ixtlilton with
Python 3.14, the Python backend, `positive_area` dry adjacency and
`min_size=0`, the two tube samples took 0.248 s and the five shell
samples took 1.205 s. Both reuse the 1.4 Å capture. Including imports,
input and initial graphs the process took 5.09 s, peak RSS 300,512 KiB.
These timings describe this run only.

With the optional Rust companion built offline, these serial groups
passed 38, 31, 36 and 35 tests respectively. The shell rigid-motion
control was outside this study.

```bash
python -m pytest --noconftest --receptor=llm tests/test_probe_access_profile.py tests/test_origin_access_bracket.py tests/test_shell_opening_study.py tests/test_single_opening.py -k "not rigid_motion"
python -m pytest --noconftest --receptor=llm tests/test_reading_topography.py tests/test_feature_face_contacts.py tests/test_feature_depth_profile.py
python -m pytest --noconftest --receptor=llm tests/test_comparative_findings.py tests/test_reporting_protocol.py tests/test_public_projection_audit.py tests/test_dfnd_documentation.py tests/test_center_volume_balance.py
python -m pytest --noconftest --receptor=llm tests/test_dfnd_anchor.py tests/test_probe_radius_tree.py tests/test_flask_benchlab.py
```

Ruff, targeted mypy including the public example, both offline register
checks and serial Sphinx HTML with warnings as errors passed. The build
used temporary links to installed extensions with notebook execution off.
Pytest ran the reader example. Defer the full suite, installed package,
platform matrix and remote CI to the regular validation checkpoint.

The [next study](boundary_passage.md) compares end-to-end communication **inside**
the thin tube with lateral openings on the same component. At 0.4 Å
the tube has two additional side openings. At 1.7 Å both end points
are excluded but the midpoint still fits. Freeze end and side supports
before testing a lattice and a bypass. Two open points could occupy
separate components or reach only the same end. No classification or
default policy changed.
