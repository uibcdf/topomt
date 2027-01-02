# Matched escape and route controls for 2LYZ

**1 January 2027.** Reuse the [captured molecular panel](static_molecular_panel_2027_01_01.md)
and the [two-mouth 2LYZ control](../archive/dfnd_2lyz_mouth_comparison.md).
The comparison concerns spherical probe access from fixed sites and
route measurement under [#188](../pending_proposals/dfnd_comparable_observables.md).

| Step | Delivery | Acceptance |
| ---: | --- | --- |
| 1 | Freeze the two anchors and exterior | Reuse the 1,001 selected atoms, their radii, two rational interior anchors and the exact point on their common hull opening. |
| 2 | Check the reference routes | Recheck the interior detour, the two exit polylines and the colliding chord. Compare the exact all-atom clearance with the public DFND route query. |
| 3 | Bound escape independently | Derive lower bounds from verified paths to a supporting hull face and upper bounds from free fit at the starting point. |
| 4 | Follow both sites across probe sizes | Reuse the molecular input and verify point fit at every cut. Capture closure separately from loss of fit. Try graph-derived exit witnesses at new radii and certify each returned segment. |
| 5 | Run original MOLE from both requested anchors | Pin the executable and original submission. Use the two fixed starts at 2 and 5 Å search radii. Record whether an origin and any tunnels are returned. |
| 6 | Exercise the original point-pair and axis queries | Request both fixed interior endpoints and the target on the hull using the original MOLE XML interface. Preserve snapped endpoints, profile results and completed empty cases. |
| 7 | Check sensitivity to the origin-depth criterion | Change the paired depth constraints only. Preserve the original defaults and identify any recovered profile, its selected origin and its displacement. |
| 8 | Measure the returned curves on the common atoms | Compare original sampled radii, exact clearance of the published polyline, connections to the requested start and hull point, and physical ownership of those positions. |
| 9 | Reproduce and validate both sides | Verify provider save/recover, the original archive hashes, exact predicates, stock Rust replay from source and an isolated TopoMT installation. |
| 10 | Publish the scoped comparison | Put the source, measurements, paths, definitions and explicit undecided questions in BenchLab and the checkpoint. |

Use the previously frozen frame. In the acceptance table, a route
is a specific polyline and the escape bound concerns the best
continuous path in the stated steric model. A MOLE result has its
own search and radius settings. A completed empty search reports a
method outcome for those settings. The exact scripts use the fixed
coordinates without a new experiment on the original specimen.

## Which available comparator answers each question?

| Question | Comparator scope for the next study |
| --- | --- |
| Site location and surface or volume on a declared input | The matched OpenCASTp analysis and the archived original CASTp records already cover defined cases in the molecular panel. Carry both definitions and membership roles with each result. |
| Route and bottleneck between specified locations | MOLE is the executable used here. Its original point-pair and axis queries have different purposes. Reuse the same tabulated endpoints when evaluating CAVER under #188. |
| Feature detection and parent-pocket score | Original fpocket and Pocketeer can supply scores and their own atom or alpha-sphere evidence. Freeze the prepared receptor before comparing ranks. Retain candidate misses. |
| Fragment-scale partition and scoring | Original AlphaSpace2 supplies a separate geometric and scoring reference where its input conditions and subpocket correspondence are met. Use the held-out criteria of [#191](../pending_proposals/dfnd_fragment_subpocket_accessibility.md). |

The [engine references](../engine_references.md) record the reviewed
original implementations. The [saved Pocketeer control](../archive/bindingmt_saved_pocketeer_receiving.md)
binds its own source frame and atom-selection map. Establish the same
occurrence and prepared input before transferring those measurements to
a new DFND capture.

## Results on the common coordinates

The [BenchLab study](../../docs/content/benchlab/molecular/2lyz/escape_and_mole.md)
contains the archived coordinates and both original-method observations.
The [DFND replay](../../devtools/benchlab/lysozyme_escape.py) uses seven
probe cuts and the stock clipper on the SciPy/Qhull mesh. The arrays
match the 1,001-site case at each cut. The original five-segment
detour clears the 1.4 Å probe and the chord overlaps an expanded
atom. The original two exit paths and the interior detour give
overlapping public and independent clearance intervals.

The independent bounds use an admissible polyline to a hull face
and the limiting radius at the start. The code verifies the
endpoint inside its triangle and verifies the supporting plane
against all selected atom centers. The outward normal continues
the free path. When the plane supports the centers, this motion
increases distance to every center. No bound from a failed
turn or connector enters the lower bound.

| Site | Proof of exit | Independent escape bracket (Å) |
| --- | --- | ---: |
| A | Three segments through the hull triangle 368, 478, 555 from the 1.65 Å capture | 1.974557–1.974558 |
| B | The original two segments to the common hull opening | 1.428154–1.428155 |

Each interval coincides with the local fit interval at the
reported precision. The last open and first excluded DFND
observations bracket the same events at 1.9745/1.9746 Å for A
and 1.4281/1.4282 Å for B. The two starting locations therefore
have different accessibility on these fixed coordinates.
Opening and parent IDs are local to the capture.

## Original MOLE results and reproducibility

The [original replay](../../devtools/benchlab/lysozyme_mole.py)
verifies the executable and core hashes of the inspected MOLE
2.5.26.10.26 build. Eight explicit-origin runs use the public
provider and verify save/recover of the original channel rows.
Four runs use the original XML interface with the same submitted
atoms. Point-pair and axis modes are experimental comparison
operations here. They are not new public provider options.

The 2 and 5 Å origin searches returned no origin and no tunnel
for either anchor. At 16 Å MOLE relocated both requests to the
same remote origin, 14.13 and 14.67 Å away. Those runs returned
no tunnels. The direct point-pair searches resolved snapped
endpoints and generated no path, including the repeated A-to-B
query with the original bottleneck parameter set to 0.8 Å.
The default straight-axis query produced no profile.

Reducing the minimum depth from 8 to 1 and minimum depth
length from 5 to 0.1 Å yielded one A profile with 27 samples.
The selected user origin was 4.58 Å from A. The first reported
profile sample was 3.29 Å from A, and the last was 3.58 Å from
the fixed hull witness. The original sampled minimum was
1.398 Å. The all-atom clearance of its exported polyline on
the common DFND model was 1.307671–1.307672 Å. Its first
sample is excluded at 1.4 Å on that model. With the two
straight connectors included, this specific route has a
clearance of 1.306611–1.306612 Å. The native spherical escape
certificates remain available independently of these search
outcomes. No ranking of tunnel detectors follows from the
different endpoint and atomic-radius conventions.

The original archive keeps exact submitted PDB bytes for
each public-adapter run. Atom labels and coordinates are
checked across submissions. The manifest binds every entry,
including original XML configuration, stdout and JSON profiles.
Replay retains source/model hashes and measures the same
exported samples without executing the C# program. A fresh
original run uses `--mole`, `--original` and `--output`
with the pinned executable and fresh destinations.

| Evidence | SHA-256 |
| --- | --- |
| DFND sweep JSON | `d4affa294b83c66c37849fe560b69a077308b7995145c2a35a8d4f5d29998a93` |
| MOLE comparison JSON | `a7422105fef22a9ca597cf33cb3035df0489b02c75083eec4b4fc1c0346dc6c5` |
| Original MOLE archive | `2ccd0bb17f1df26d9d990acf39c626096b07dfd6e3666f8ec7b96f0bce66976e` |

On Ixtlilton with `MolI_dev@3.14`, the source DFND replay took
80.35 s and peaked at 566,052 KiB. The original execution plus
MOLE comparison took 51.52 s and peaked at 410,932 KiB. Each
numerical query uses one worker. The processes include different
operations and are recorded for reproducibility.

## Package verification

The isolated wheel uses clean source revision `2863ae9d` and
the [single-hook build recipe](depression_controls_2026_12_31.md#installed-replay)
with versioningit 2.3.0. The packaged 2LYZ ZIP matches the
source bytes. To replay from outside the checkout, set
`PYTHONPATH="$target:$root"` where `target` contains the two
installed wheels and `root` supplies the benchmark driver.
Use `--installed "$target"` for the strict escape replay and
the original evidence reader for the archived MOLE comparison.

| Artifact | SHA-256 |
| --- | --- |
| TopoMT 0.5.0+1395.g2863ae9d | `0906e69701d4e499d14c684e17da105b511c6d44c16700d4e51fc693c1a388a6` |
| Stock companion wheel | `b12787f6ea734ba8aba22e39046adbe671d000cd5ecadd46b6e98deea6df4758` |
| Loaded Rust clipper | `dc1b57e0c4a2e306da4fe993569146166a03a50f06ec97cbeea313eb7e2124a8` |

The installed escape and original-output replays reproduced both
comparison receipts. The escape replay took 98.34 s and peaked
at 572,040 KiB. Recomputing the saved MOLE profile measurements
took 19.09 s and peaked at 407,760 KiB. The directed group
passed 111 tests. Repository Ruff lint and formatting, scoped
mypy, source links and the two offline indexes passed.
The one-worker Sphinx build ran with warnings as errors and
notebook execution disabled. It produced 693 HTML pages.
The two affected pages had 1,159 resolving local links and
six byte-identical downloads.
