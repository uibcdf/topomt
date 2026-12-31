# DFND theory and method documentation: source checkpoint

Date: 2026-11-09. Owner: [#170](https://github.com/uibcdf/topomt/issues/170).
Scientific source reviewed: `a5a81deee74b97301b88425cee122e3f1f3e28d8`.
Delivery: [DFND: Theory and Method](../../docs/content/dfnd/index.md).
The [proposal and critical review](documentation_section_plan.md) remain as
dated design history. This checkpoint qualifies documentation/source examples,
not an installed release, live-site deployment or scientific algorithm fix.

The later same-day [cross-source audit](../archive/dfnd_approach_and_presentation_audit_2026_11_09.md)
is **resolved and archived**. It identified a non-default shared-face admission
discrepancy in the explanation and additional reference/pedagogy gaps. Their
documentary corrections were delivered in `fc45997` and `84f963a` under the
closed [#173](https://github.com/uibcdf/topomt/issues/173), as recorded in the
[resolution report](../archive/dfnd_method_book_semantics.md). Earlier delivery
and reader checks below remain valid within their scope; they did not exercise
every described policy and are not exhaustive semantic qualification.

## Inferred windows on both bends and the ambiguous transition

The [protocol](inferred_course_extent_protocol.md) was fixed at
`c3f380c2`. The [BenchLab study](../../docs/content/benchlab/synthetic/tapered_oblique_trench/inferred_windows.md)
infers its courses and keeps the three direction scales independent
of its volume cuts. Each bend recovers the complete middle half of
both withheld reference boxes in both layouts. Neither groove
claims the narrow-end box, and both elbow witnesses stay unassigned.
On the independent transition, the five agreeing cleft segments
are isolated and each fails the minimum-length condition.

| Case | Tracked receipt SHA-256 | Course and shape | Volume repartition |
| --- | --- | ---: | ---: |
| Right angle | `f0fce1262aec2539c8def84da7bb503df6786b9f5ced8bca92ec825fc26a2d22` | 27.10 s | 111.03 s |
| Oblique taper | `d0b1a67d87f71bce7d504c47c40b331ad0d0b7246213aa40fa602a708bff51a0` | 57.49 s | 155.99 s |
| Transition | `772c15e353821997c4563fb021df30297abca9177d4cd05b7f240aab8a8ce9f4` | 27.56 s | Not applicable |

The executions used strict Python with SciPy/Qhull in
`MolI_dev@3.14`, with one worker and one numerical thread per
process. The largest peak RSS in these measurements was
260,260 KiB. They qualify discovery on the specific planar frame
and the tested probe, together with a geometry-specific
abstention check.

The [panel readback](../../docs/content/benchlab/synthetic/tapered_oblique_trench/inferred_readback_v1.json.gz)
has SHA-256 `880cc66d7e710b9c7568380cd540bb84accd80c8a038d752d6b313476533845a`.
It completed in 216.94 s with 326,264 KiB peak RSS. On both
bends it reproduces the measured partition through the public
reader and verifies routes, absolute volumes and the unresolved
volume on the original parent. The trusted save/readback and
rename checks preserve the evidence under pm.
The 53 directed tests, Ruff, targeted mypy, the report indexes and
offline comparative consistency passed. Full-suite and release
qualification remain separate.
The warnings-as-errors Sphinx build for `12c65f2b` rendered 658
pages in 127.20 s and peaked at 555,284 KiB RSS. Notebook execution
was disabled. The offline verifier checked 345,899 links in 57.60 s
and the four linked receipts matched their tracked bytes.

## Fixed-course extent on right-angle and oblique bends

The [protocol](fixed_course_extent_protocol.md) was frozen in
`e5809216` before the live comparisons. The
[BenchLab study](../../docs/content/benchlab/synthetic/tapered_oblique_trench/index.md)
measures the same three physical sections in each window before
refining the volume partition. The refined volumes and opening
incidence reproduce all five original parts in both cases.
Exact independent clear boxes are recovered in full.
The parent-level evidence includes both exclusive volumes, all
unassigned volume and separate course and connector observations.
The live readback checks the public partition, original opening,
routes and volume balance. The trusted save/readback and renaming
checks preserve the measured support and evidence under pm.

| Case | Tracked receipt SHA-256 | Wall time | Peak RSS |
| --- | --- | ---: | ---: |
| Right angle | `2d3a15c77afba4bdd6153020b8275499f4696b265dcf938db00f0ef0c4b8cc02` | 161.96 s | 260,836 KiB |
| Oblique taper | `46e9b9e3568ae9d2f19dbffbba75a9c8daabd28ca0d30a4060acaa2406b6dc18` | 244.44 s | 326,788 KiB |

Each replay used strict Python, SciPy/Qhull and one worker with
one numerical thread in `MolI_dev@3.14`. The resource limits were
4 GiB per process, 270 CPU seconds for the right-angle case and
320 CPU seconds for the oblique case. The independent reference
still reproduces the previously archived right-angle grid bounds
exactly. These results qualify the declared windows and trusted
parent-level readback on these two geometries.
The 47 directed tests, Ruff, targeted mypy and the development
record checks passed. Full-suite and installed-release verification
remain separate.
The warnings-as-errors Sphinx build for `52a41d87` rendered
657 pages in 122.49 s with 555,272 KiB peak RSS. The offline
verifier checked 344,732 links in 57.29 s. Notebook execution
was disabled. The new study is navigable from the original
bend and both linked receipts match the tracked files.

## Whole-pocket bend extent

The [protocol](bent_trench_extent_protocol.md) was frozen at
`d8c6c307`. The [BenchLab comparison](../../docs/content/benchlab/synthetic/bent_trench_width/extent.md)
reproduces the exact four-plane attribution. The new six-plane
layout exposes a false 7.92 Å³ groove attribution and 2.44%
overlap. A half-probe-radius margin removes both in this case.
The remaining volumes preserve the original sector balance,
opening incidence and the two independent prism fractions.
The full volume of each cut slab lies inside its independent
lattice bounds.

The [receipt](../../docs/content/benchlab/synthetic/bent_trench_width/extent_v1.json.gz)
has SHA-256 `65384c1106a5a2a962da84f9a03c252fa15bd8024e1a52e284d4d7ebbe463b93`.
Two strict Python/SciPy/Qhull replays gave identical bytes.
They took 130.41 s and 130.07 s using one worker and one numerical
thread in `MolI_dev@3.14`, with up to 225,896 KiB RSS. The 62 directed
tests, Ruff, targeted mypy, report indexes and comparative record
consistency passed.
Full-suite and installed-release qualification are outside this
verification.
The warnings-as-errors Sphinx build for `b0944c51` rendered 656 pages
in 116.35 s with 551,676 KiB peak RSS. The offline verifier checked
343,565 links in 49.45 s. Notebook execution was disabled. The
study is reachable through BenchLab and its linked receipt matches
the tracked bytes.

## Internal neck without a parallel hull face 2026-12-30

The [internal-neck protocol](trench_internal_neck_protocol.md) was
fixed in `9c700219`. The
[BenchLab comparison](../../docs/content/benchlab/synthetic/trench_and_recess/irregular_transfer.md#recovering-a-neck-without-a-parallel-hull-face)
uses the same 92 witnesses for both proposal routes. Hull normals
produce no candidates. The mesh supplies one plane from 56 distinct
triangles, with a connected base patch and complete closure at
1.5625 Å. The base and enclosed volumes fall within the independently
widened bounds. The registry and the wet and dry signatures are
checked before and after the inference.

The [receipt](../../docs/content/benchlab/synthetic/trench_and_recess/internal_neck_v1.json.gz)
has SHA-256 `43d908872a22152ea2ed98470168cc33a9e97199c6400a40b5e4722980598a3e`.
The two strict Python/SciPy/Qhull runs matched byte for byte.
They took 25.66 and 25.17 s with up to 217,468 KiB RSS, one worker
and one numerical thread. Replaying the prior oblique study after
sharing the checks reproduced its tracked bytes in 23.35 s.
The 42 directed tests, Ruff, targeted mypy and the development
record checks passed. The full unit suite and release matrix were
outside this verification.
The warnings-as-errors Sphinx build for `0a1abfc1` rendered 655 pages
in 123.61 s and peaked at 551,008 KiB RSS. The offline verifier checked
342,989 links in 51.38 s. Notebook execution was disabled and the
linked download matched the tracked receipt.

## Bent and oblique transfer controls 2026-12-30

The [protocol](trench_irregular_transfer_protocol.md) was fixed at
`0ed8e742` before the first replay. The [BenchLab transfer](../../docs/content/benchlab/synthetic/trench_and_recess/irregular_transfer.md)
obtains two separating end cuts whose pieces still meet the original
mouth of the unequal-arm bend. Both stations have independently
cleared roof paths on each side. The irregular floor retains a
surviving recess behind an inferred oblique neck. The plane agrees
with the exact transformed reference. The base and closed volumes
fall in separate conservative bounds derived from the perturbed ball.

| Receipt | SHA-256 | First replay | Repeat | Peak RSS over both runs |
| --- | --- | ---: | ---: | ---: |
| Bent trench | `d0e2c824fe3ade37d106c08637e89b49ad62072442bd5b2b37535faa902440e2` | 16.56 s | 16.19 s | 222,932 KiB |
| Oblique recess | `24835595d69bd60682653d2dff523cc9b03125c65c609472511b75333056ac7e` | 22.20 s | 22.24 s | 217,292 KiB |

Both repeated receipts matched byte for byte. Reusing the planar
eligibility check also reproduced the original regular lateral receipt
byte for byte in 18.77 s. Executions used strict Python, SciPy/Qhull,
one worker and one numerical thread, with a per-process ceiling of
4 GiB of address space and 175 CPU seconds. Host memory pressure was
zero at preflight. The evidence qualifies these two transfer controls.
The 39 targeted inference, graph and public-geometry tests passed, as
did Ruff, targeted mypy and the developer-guide checks.
The warnings-as-errors Sphinx build for `90a17550` rendered 655 pages
in 108.73 s with 550,480 KiB peak RSS. The offline verifier checked
342,986 links. Both new downloads matched their tracked bytes and
notebook execution was disabled.

## Inferred trench ends and recess sections 2026-12-30

The [protocol](trench_end_inference_protocol.md) was fixed in `a6ccfa8b`
before the first replay. The [BenchLab comparison](../../docs/content/benchlab/synthetic/slotted_trench/trench_end_inference.md)
infers terminal cuts from the exposed hull face and complete end-wall
grids. It proposes a separate class of section from enclosed native
descendants across radii. The earlier reference cuts and volumes enter
only after proposal and partition. The three recess sections and
their volumes match their independent records. The terminal volumes
lose fit at cut closure and preserve their detours at the base radius.
They have no new enclosed descendant at either sampled larger radius.

| Receipt | SHA-256 | Wall time | Peak RSS |
| --- | --- | ---: | ---: |
| Shallow | `84abca584539b128398278bcffa7fb05d2e866659a7a332f49a478a1ac1aca88` | 15.35 s | 189,536 KiB |
| Deep | `f925660d49b9a7184f6d7594607d40bd48155ee1ad0b93fe105ef2575ba65dff` | 31.40 s | 203,900 KiB |
| Equal depth and width | `6497c13631f451b40e1a47d64d1995e14d267d40238e4b57d8e5fecb3441f306` | 19.58 s | 198,132 KiB |
| Lateral recess | `84af531324028bdcf0dd92a53f04412df4ba385ba6f0dc19705bbecd52830508` | 20.67 s | 214,348 KiB |
| Paired recesses | `e9cc8cf5230554e5e656cd639b06845c64f0d92a5f2d500a5988e0c49cfa7e2b` | 24.83 s | 213,976 KiB |

Two passes gave the same source captures, candidate planes, inclusion
links, opening assignments and volume intervals. The later receipts
also retain the enclosed and open inventory at each sampled radius.
The Python strict SciPy/Qhull replay used one numerical thread and one
worker with per-run ceilings of 4 GiB address space and 145 s CPU.
The host memory pressure was zero during the preflight.
The focused inference, replay and public transfer panel passed 42
tests in 18.46 s. Ruff, targeted mypy and both developer-guide
indexes passed.
The warnings-as-errors Sphinx build for `ce8b06f1` rendered 654 pages
in 111.06 s with 551,672 KiB peak RSS. The offline verifier checked
341,824 links and the five new downloads matched their tracked bytes.
Notebook execution was disabled.

## Trench-end continuation and loss of fit 2026-12-30

The [trench-ends protocol](trench_ends_protocol.md) was reserved in
`5719b739` and its shared volume arrangement was fixed in `f479479e`.
The [BenchLab study](../../docs/content/benchlab/synthetic/slotted_trench/trench_ends.md)
uses the frozen shallow, deep and equality fixtures and the existing
lateral and reflected paired controls. It independently verifies
every end-wall bound and witness route. The measured public volume
intervals conserve the parent and reproduce the earlier central slab
in the same arrangement. Wet and dry keys, parent and mouth IDs, and
the base-radius accessibility of the witnesses agree on readback.

| Receipt | SHA-256 | Wall time | Peak RSS |
| --- | --- | ---: | ---: |
| Shallow | `d34d8b1e81553300b8f0533b56b276c416bfba42b5c24c150a878dac21f9c880` | 17.64 s | 185,588 KiB |
| Deep | `910a04514810d4913b1bbac014cee09cc1a1b3b5d3d925b6f9a3b3428c210a84` | 37.47 s | 196,660 KiB |
| Equal depth and width | `ed9d5084059684b789f063b7692c0e3fb4fcf66329c0777816e783de86bd109d` | 24.73 s | 192,168 KiB |
| Lateral and paired recesses | `091ddeec3218fd60663dcb23e077c1681b52d0c5175a5f16bc007fa0b98c0741` | 3.23 s | 167,844 KiB |

The shallow repeat took 18.75 s and gave identical receipt bytes.
Captures used one strict Python worker and one numerical thread with
SciPy/Qhull in `MolI_dev@3.14`. The 4 GiB address-space and 175 s CPU
ceilings applied to each run. The shared host had about 49 GiB memory
available and zero memory pressure at launch. No allocation was assumed.
The controls resolve the supplied terminal cuts. Wider automatic extent
selection and public registration remain under the static gates.

The selected BenchLab, transfer and saved-result panel passed 39
tests in 20.21 s. Four relevant public reader examples also passed.
The first, broader 67-test selection reached its 110 s CPU budget
after 54 progress events. The successful narrower runs qualify the
stated scope. Full reader-suite evidence remains separate. Ruff,
targeted mypy and both developer-guide indexes passed.

The warnings-as-errors local Sphinx build for `727a175c` produced
653 pages in 115.13 s with one worker and 549,344 KiB peak RSS. The
offline checker verified all 340,658 local links. The four files
downloadable from the new page matched the receipts byte for byte.
Notebook execution was disabled.

## Static morphology admission and inventory 2026-12-30

The [closeout protocol](static_morphology_closeout_protocol.md) was
reserved in `d70b20f2`. `305f3d08` corrected the slotted-probe radius
and reserved the exact maximum test before its execution. The
[public study](../../docs/content/benchlab/synthetic/slotted_trench/whole_shape_admission.md),
its six receipts and the [source inventory](../evidence/static_synthetic_inventory_v1.json)
are tracked in `17e5996e`. The [gate review](static_projection_gates.md)
records the scientific and public scope of each result.

| Control | Receipt SHA-256 | First replay | Repeat | Peak RSS |
| --- | --- | ---: | ---: | ---: |
| Shallow | `7654ee4c6c1f169ac57a1855436d522d70708b17935a2bae8d36661bf75b773c` | 30.68 s | 31.68 s | 190,732 KiB |
| Deep | `8013600167331555cb1941804f5d925c55cc639084d0fd70503601b1e54b1812` | 59.33 s | 65.26 s | 203,700 KiB |
| Equal depth and width | `fc20ebd6a08def8b703cdeb71a72d6104bb6d43f589b3184705df42d5b50e472` | 41.79 s | 41.89 s | 196,712 KiB |
| Six slot openings | `6ccb509a1842ef829b75fb41b47ca4d3487407526abfd74e6e2b5c6066c57911` | 9.11 s | 7.87 s | 200,012 KiB |
| Closed slot | `b3c8b3e8e4d259ac3049863d98969bf12a301b97fbe6ac6ecb364e010cc8be53` | 8.08 s | 8.09 s | 199,328 KiB |
| Recess readback | `9c3e0423df722cf9b1c4552644afec8ad6fe31afa890b9c0fa5028c7d2afafe7` | 6.19 s | 6.46 s | 170,828 KiB |

The Python strict DFND replays used SciPy/Qhull, one worker and one
numerical thread in `MolI_dev@3.14`. All six receipts reproduced
byte for byte. The captures preserved both graphs and
the public record through the slab and atom-role checks. The exact
clearance-maxima enumeration rechecked the independent original power
cells. It found no admissible interior maximum in the shallow case
and 12 and 4 in the deep and equal-depth controls, respectively. A
second probe at 3.90625 Å fits behind the verified covered hull in
both deeper controls. At 0.9375 Å the three measured slab fractions
are 78.50%, 78.50% and 78.22%. The remaining extent still requires
an interpretation before whole-feature admission.

The public registry tests passed 75 checks with two Rust cases
skipped in the shared environment. Both skipped comparisons then
passed in an isolated load of the official ABI-1 companion. Its
offline single-job build used the locked sources and produced
`5035024c2eed7b8c93896ba0d371f59abe9c0024dc0a240841c1a17e95e05b67`,
the same SHA-256 as the earlier receiving checkpoint. The independent
receipt, atom, wet–dry, chemistry and pose panel passed 74 checks.
Ruff, targeted mypy and both developer-guide indexes passed.

The source wheel for `17e5996e`, built and installed in isolated scratch,
passed six installed API checks in the Conda Python with the same Rust
companion. These cover axial room backend agreement, dry relief, a wet–dry
relation, a projected interface and wall/group area. The wheel
`topomt-0.5.0+1343.g17e5996e-py3-none-any.whl` had SHA-256
`f7b4cd6955a70e1ec39795ef4ee4367296a9770adb0886549b99e1c9fd8595b1`.

The warnings-as-errors local Sphinx build of that source revision generated
652 HTML pages in 126.66 s wall time with one worker and 574,624 KiB peak
RSS. The offline site check verified 339,497 local links and the six
whole-shape downloads matched the committed receipts byte for byte.
Notebook execution was disabled. The checks qualify this selected panel
and local rendering. Full-suite, support-matrix and hosted publication
evidence remain separate.

The source inventory now follows MyST catalogue-PDB downloads from
indexed BenchLab studies. The initial scan recorded 42 candidate
matches and 31 unresolved entries. The recovered links add four
matches, leaving 27 unresolved. All four linked PDBs match the source
SHA-256 in their independent reference records. This corrects source
discovery. It leaves validation status at the level of each tested profile.

## Recess lineage across probe radii 2026-12-29

The [protocol](recess_radius_lineage_protocol.md) was committed as
`98c21b3a` before the study. The [BenchLab page](../../docs/content/benchlab/synthetic/trench_and_recess/recess_lineage.md)
and both receipts are tracked in `78fdbfd3`. The follow-up remains within
[TopoMT #178](https://git.uibcdf.org/MolI/topomt/issues/178).

| Control | Receipt SHA-256 | First replay | Repeat | Peak RSS |
| --- | --- | ---: | ---: | ---: |
| Lateral | `0fd1e9199d7fa83b4c1799687185fbec8f968c6b49583bd52d75b36bc10d5966` | 38.24 s | 38.52 s | 237,420 KiB |
| Paired | `3573131d9fc48e81b893fd84d5caaeaff35043f9cdcf5c5cc4d8dfa0b057a5ad` | 44.36 s | 45.26 s | 231,344 KiB |

The Python strict backend used SciPy/Qhull in `MolI_dev@3.14`, with
one worker, one numerical thread and one mesh reused across radii per
case. Both receipts reproduced byte for byte. The lateral case reuses
the inferred neck. The paired case uses
its two independently verified necks. The selection retained two
fixed witnesses in each of the three interiors. All six stayed free
at all radii. At contact, the witnesses and the held-out reference
centres locate the same distinct void for each original interior.
The complete blocked planes, nested free sets and connected clipped
parts establish geometric inclusion. The local 0.762 Å³ cut in the
remaining lateral pocket has a separate source.

The native inclusion links recover one smaller-probe parent with
two larger-probe components in the lateral case and three in the
paired case. Each original hull mouth has one continuation. The
public multi-radius profile and readback across the captured radii
agree on the access interval. The scientific result qualifies
correspondence of measured spatial supports on these two fixed
models. Feature classification and registration have their own
acceptance controls.

The 157 directed tests passed, including the fixed-point access profile,
the paired reference and the earlier cut and bypass controls. Ruff,
targeted mypy, the report index and the offline comparative checks
passed. The full test suite and remote CI remain deferred.

The HTML build from `78fdbfd3` used `topomt-dev`, one worker,
warnings as errors and notebook execution off. It took 129.30 s
and used 572,968 KiB peak RSS. Both linked downloads match the
tracked bytes. The offline navigation check verified 651 pages
and 338,336 local links.

## Inferred lateral neck and bypass 2026-12-29

The [protocol](lateral_neck_inference_protocol.md) was committed in
`644e7e28` before the geometry runs. The [BenchLab study](../../docs/content/benchlab/synthetic/trench_and_recess/lateral_neck.md)
and its four receipts are tracked in `439373ad`. The follow-up stays
with [TopoMT #178](https://git.uibcdf.org/MolI/topomt/issues/178).

| Control | Receipt SHA-256 | First replay | Repeat | Peak RSS |
| --- | --- | ---: | ---: | ---: |
| 0.9375 Å | `89b8b0a2969e638ba65246b1286605f256dca788d16f897ca01d3c9588fd23e8` | 36.14 s | 36.76 s | 197,964 KiB |
| 1.09375 Å | `ea472b96ee4dfc6151c0282fcb8a83e6188c1669676b0368a81f22405e0b6ae9` | 30.16 s | 32.33 s | 197,948 KiB |
| 1.25 Å | `9ff3f7e206a08544089fdb6da9ba65f59f063bc30774f04216847a73950e2d78` | 29.25 s | 28.45 s | 196,300 KiB |
| Two depressions | `2eae50222d92207927ab160976db928dff161fce30ff90c4e084e5a1154ac2c3` | 8.39 s | 7.96 s | 178,552 KiB |

The strict Python backend used SciPy/Qhull, one worker and one numerical
thread in `MolI_dev@3.14`. All four receipts reproduced byte for byte.
The input to the search is the measured straight
course plus the atoms and the original wet component. The exact reference
neck and held recess position are evaluated after selection. Nine candidate
patches at each open radius give seven qualified cuts. The minimum agrees
with the reference at y = 5 Å in both captures. The distal piece retains
the recess witness and lacks an opening. The course prism, total volume
and original mouth are preserved. The independent area and volume bounds
agree with the measured intervals.

At 1.25 Å, the actual recess is an enclosed 48.043 Å³ void. The search can
still isolate a 0.762 Å³ piece of the residual pocket at y = 3.125 Å.
That measurement describes a different piece. Use the result to guard
distal identity across radii before considering public promotion. In the
independent two-depression control, closing either or both low passages
leaves an all-atom-checked upper route. The complete divider leaves two
pieces that both retain access to the physical opening. Original native
wet and dry evidence and public records were checked in all four runs.

The 121 directed tests passed, including native passage and bypass
controls, the archived trench measurements and developer-guide checks.
Ruff format and lint, targeted mypy, the report index and the offline
comparative check passed. The complete test suite and remote CI are
deferred.

The HTML build from `439373ad` used `topomt-dev`, one worker, warnings as
errors and notebook execution off. It took 131.54 s and used 572,776 KiB
peak RSS. The offline navigation check verified 650 pages and 337,756
local links. All four linked downloads match the tracked bytes.

## Lateral recess transverse transfer 2026-12-29

The [protocol](lateral_recess_transverse_protocol.md) was reserved in
`67828427` before executing the comparison. The [study page](../../docs/content/benchlab/synthetic/trench_and_recess/lateral_support.md)
and its three compressed replay receipts are tracked in `76fc81cb`.

| Probe (Å) | Receipt SHA-256 | First replay | Repeat | Peak RSS |
| ---: | --- | ---: | ---: | ---: |
| 0.9375 | `1bc9d2cbb6ab96078c7cdbbd2efc6f2f63e7a02cddc16dc2a09923abb31fb0e6` | 67.77 s | 70.76 s | 210,212 KiB |
| 1.09375 | `6dc2fcdc6dc64d06cb84ef73d9a2886020a9c8238772bb5d6bbb7b16dadca502` | 64.49 s | 63.87 s | 210,084 KiB |
| 1.25 | `a65da412b30fecf65a5290935ba0e22de05f17acab6337b25b3bdb4353e1c365` | 28.38 s | 27.57 s | 209,336 KiB |

The strict Python backend used SciPy/Qhull and one worker in
`MolI_dev@3.14`. All three receipts reproduced byte for byte.
Each replay checks the archived independent geometry and
capture identities. The two open probes and both station sets show that a
known neck plane lets repeated sections retain the full trench prism and
exclude the recess. The end planes alone retain the recess witness in the
course part. This limits the result to a supplied separator. The next
experiment must propose its own candidate and check for bypasses.

At 1.25 Å the neck is at contact and the recess remains habitable as an
enclosed `Void`. The public readback preserves the exposed mouth and the
curved wall areas by source atom, including the four atoms with disjoint
wall patches on both sides. Save and reload preserve the registry, wet
graph signature and dry cell IDs in all three captures. The raw dry graph
signature agrees with the archived paired result.

The 79 directed tests passed. Ruff, targeted mypy, the report index and
the offline comparative checks passed. Following imported modules with
mypy also reports errors in modules outside this experiment and missing
type information for dependencies. The full suite and remote CI are deferred.

The HTML build from `76fc81cb` used `topomt-dev`, one worker, warnings as
errors and notebook execution off. It took 126.32 s and used 571,684 KiB
peak RSS. The offline navigation check verified 649 pages and 337,173 local
links. All three linked downloads match the tracked bytes.

## Bent trench transverse support 2026-12-29

The [protocol](bent_trench_transverse_support_protocol.md) was
reserved in `b71a6d88` before either solver run. The
[study page](../../docs/content/benchlab/synthetic/bent_trench_width/transverse_support.md)
and receipts are tracked in `aad1ac58`.

| Layout | Receipt SHA-256 | First replay |
| --- | --- | ---: |
| Four planes | `807426ddb22b93517fb7a24912fc3fc366740c69edd61b10a918e5eb4666319c` | 66.64 s |
| Six planes | `3e15f6d2d5e3e4190d00934dc684724e1ebdfe2a5c2f134fbcb5a871308e8211` | 73.38 s |

The Python backend used SciPy/Qhull and one worker in
`MolI_dev@3.14`. Both layouts preserve the captured registry,
opening and graph identities and reproduce the coarse sector
volumes. The all-atom tests qualify the interior witnesses.
In both station sets, requiring repeated section membership
recovers the full cleft prism and leaves the narrow-arm far end
outside the groove. The observed shares describe the tested
finite sections and clipped parts.

The replays used up to 224,900 KiB RSS. The four- and six-plane
receipts reproduced byte for byte in 64.18 and 69.93 s. The 71
directed tests passed, including previous local morphology, bound,
incidence and reporting checks. Ruff, targeted mypy, the
report-index check and the offline comparison check passed.
Full tests and remote CI remain deferred.

The HTML build from `aad1ac58` used `topomt-dev`, one worker,
warnings as errors and notebook execution off. It took 120.91 s
and peaked at 569,672 KiB RSS. The figure and both downloads
match the tracked bytes. The offline navigation check verified
648 pages and 336,018 links.

## Bent trench sections 2026-12-29

The [section-chain protocol](bent_trench_connected_sections_protocol.md)
was reserved in `203f087e`. Both
[section replays](../../docs/content/benchlab/synthetic/bent_trench_width/sections.md)
and the independent prism checks are tracked in `30cf1cfc`.
The four-plane receipt SHA-256 is
`601e2b6059ed5502c67bf63e7e8ca824e3879f572cb191d336f2044f23caa177`.
The six-plane receipt SHA-256 is
`496d491387ec1234fae5da9a978576ccb3a4a02c663a67370ef285766539d356`.

The experiment uses the strict Python partition kernel behind the
public query. It additionally reads the clipped geometry to locate
the route inside the pieces and its exact crossings on the planes.
Both layouts reproduce the archived coarse sector volumes and
opening incidence. The independent all-atom check verifies the
course, each prism and the clear transverse bridge to the portion
of the cleft prism missed by the refined chain. The registered
parent, mouth and capture fingerprints agree before and after.

The four-plane and six-plane runs in `MolI_dev@3.14` took
62.38 and 64.36 s with one worker and peak RSS of 225,456 KiB.
Both receipts reproduced byte for byte on a second run.
The 68 directed tests passed, including the crossing, coarsening and
clear-prism controls, earlier morphology cases, and reporting checks.
Ruff, targeted mypy and the offline indexes passed. Full tests and
remote CI remain deferred.

The HTML build used the `30cf1cfc` archive, `topomt-dev`, one
worker, warnings as errors and notebook execution off. The build
took 126.86 s and peaked at 567,280 KiB RSS. The figure and both
downloads match the tracked bytes. The offline navigation check
verified 647 pages and 335,442 links.

## Bent trench coverage 2026-12-29

The [coverage protocol](bent_trench_coverage_protocol.md) and
its controls were reserved in `eaace539` before computing the
reference. The [study](../../docs/content/benchlab/synthetic/bent_trench_width/coverage.md)
and the public replay are from `b184c050`. The coverage receipt
SHA-256 is `cd2793ef4e5766448e89397caa1774cf19b0a4bd8555bb5b681d958261bbea87`.

The independent lattice bounds span the total opening area and
volume and the nine plane sectors. The largest reported share
interval is 0.846 percentage points at 128 subdivisions per
pitch. The strict Python capture in `MolI_dev@3.14` uses
SciPy/Qhull, shared faces, positive-area dry adjacency and one
worker. The four sections recover all sector volumes and
preserve the original registry and wet and dry graph identities.
Sector opening incidence agrees wherever the independent bounds
decide whether free area is present. Plane positions are read as a
ratio of offset to normal coefficient, including rational cuts.

The independent calculation used 8.19 s and 174,992 KiB RSS.
The replays with the public partition produced identical bytes in
81.24 and 79.62 s, with peak RSS of 224,940 KiB.
The 63 directed tests passed. They cover the new lattice bounds,
arrangement evidence, course classification and readback, previous
slotted, folded and U controls, and the reporting protocol. Ruff,
targeted mypy, the report-index check and the offline comparison
check passed. Full tests and remote CI remain deferred.

The HTML build used the `b184c050` archive, `topomt-dev`,
one worker, warnings as errors and notebook execution off.
It took 115.90 s and peaked at 571,092 KiB RSS. The rendered
figure and the downloaded coverage receipt match the archived bytes.
The offline navigation check verified 646 pages and 334,290 links.

## Unequal-arm bend 2026-12-29

The [predictions and fixture](bent_trench_width_control.md) were
committed in `0d634cf0` before the first solver run. The
[study and readback](../../docs/content/benchlab/synthetic/bent_trench_width/index.md)
are from `e2bf956c`. The receipt SHA-256 is
`01217ef1bbb6271875cb7c0fc29efdddd125403bea16d1f0bf6a44c132e223b0`.
Two serial replays in `MolI_dev@3.14` matched byte for byte and
took 38.81 and 38.46 s, peaking at 259,680 KiB RSS. The strict DFND
capture used SciPy/Qhull, shared faces, positive-area dry
adjacency, the Python backend and one worker.

The independent geometry bounds both reference strips and checks
the clear paths and blocked chord. The captured parent and mouth
retain the two local shapes and five unresolved spans at every
window through roundtrip with a different unit policy and rename.
The 58 directed tests cover the new bent trench, earlier course,
slotted and folded controls, the open U and reporting protocol.
Ruff, targeted mypy and the report-index and comparison checks
pass. Full tests and remote CI remain deferred.

The offline HTML build from `e2bf956c` used `topomt-dev`,
one worker, warnings as errors and notebook execution off.
It took 118.25 s and peaked at 570,348 KiB RSS. The rendered
figure and receipt download match the tracked bytes. The local
navigation check verified 645 pages and 333,143 links.

## Trench direction and window depth 2026-12-29

The [follow-up](../../docs/content/benchlab/synthetic/slotted_trench/index.md#measuring-across-a-longer-stretch-of-the-route)
at `fa18f996` reused the frozen paths and atom models. The
[protocol](trench_course_and_window_protocol.md) fixes the three
window sizes, wall bounds and clear path tests. The diagnostic took
88.07 s and peaked at 172,288 KiB RSS with one native thread in
`MolI_dev@3.14`. The [course replay](../../docs/content/benchlab/synthetic/slotted_trench/course_review_v1.json.gz)
has SHA-256 `7916efe337beb8b67074d63ab15a54534f847d3b43ed471dbad05e29a5d68f9d`.
It carries the input hashes, measured spans and comparison bounds.

The 56 directed tests include the new exact wall and window checks,
the paired native slotted trench replay, the bent course, the fold,
the open U and the reporting protocol. Repository-wide Ruff,
targeted mypy, the report-index check and the offline comparison
check passed. These checks apply to the BenchLab diagnostic.
The full test suite and remote CI remain deferred.

Sphinx built the HTML from the `fa18f996` source archive with
one worker, warnings as errors and notebook execution off, using
`topomt-dev` and the repository source for the package import.
The build took 117.22 s and peaked at 565,352 KiB RSS.
The offline verifier checked 644 pages and 331,994 local links.
The downloaded replay matched the tracked bytes.

## Slotted trench 2026-12-29

The [transfer page](../../docs/content/benchlab/synthetic/slotted_trench/index.md)
at `696054d4` follows the [predictions](slotted_trench_controls.md)
and inputs frozen in `8a883e81`. A preflight check on the inputs
identified contact at the two outermost endpoints even without
the lip at 1.5625 Å. This negative control was recorded before
the first validator or native run.

The [reference](../../devtools/benchlab/slotted_trench_reference.py)
at `db6c6ca4` precedes native evaluation. The complete power-cell
inventory, individual anchor ownership and volumes were checked at
each radius. The [replay](../../devtools/benchlab/slotted_trench.py)
at `45b2758d` used SciPy/Qhull, one worker and the same isolated Rust
extension as the [paired study](#paired-entrances-2026-12-29). Each
backend checked 1,187 wet node and 102 hull patch witnesses. The wet
and dry signatures and the ordered dry cell IDs agree (2,796 dry
cells across the panel per backend). All 70 clear and 14 blocked
routes agree. These elapsed times include the verification workload,
notebooks excluded. They are costs of the study on a shared host.

| Model | Independent reference (s) | Python and Rust together (s) | Peak RSS, reference / replay (KiB) |
| --- | ---: | ---: | ---: |
| Shallow | 39.95 | 59.57 | 170780 / 197600 |
| Deep | 119.19 | 127.10 | 175656 / 213496 |
| Boundary | 67.22 | 74.73 | 174604 / 201632 |
| Slot | 146.16 | 124.86 | 177060 / 216636 |

The new example ran against the 1.25 Å capture. It gave six openings,
a blocked vertical route and a measured offset route with capacity
about 0.142000117 nm. Its capture signature was unchanged.
The 87 targeted tests covered independent geometry and native transfer,
earlier shape and paired controls, center volumes, access and route
clearance. Ruff passed repository-wide and mypy passed on the five
new Python files and the configured Topography checks.

The offline HTML build in `topomt-dev` used one worker, warnings
as errors and notebook execution off. Navigation passed on 644 pages
and 331,987 local links. The two new figures and eight downloadable
files matched the committed inputs. Full tests, remote CI and release
qualification remain separate. The public classifier is unchanged.

## Paired entrances 2026-12-29

The [fourth control](../../docs/content/benchlab/synthetic/trench_and_recess/paired.md)
at `d18ccaa9` compares both ends of a single trench.
The [reference](../../devtools/benchlab/paired_recess_reference.py)
at `5a37234d` verifies the complete reflected model at all four
radii. Equal radii permit a checked reprobe of the first proof.
The clipped terminal boxes transfer by identity of bounds, sites
and radii after reflection. The four independent runs took 106.81,
41.32, 40.61 and 44.27 s with peak RSS 151724 KiB.

The [strict replay](../../devtools/benchlab/paired_recess.py)
at `e6ffad62` uses the same isolated release extension as the
[lateral control](#lateral-recess-2026-12-29) and one worker.
Python and Rust agree on all four SciPy/Qhull inputs including
the wet and dry graphs, openings, wall and volume checks, profiles,
routes and public records. Each backend checked 529 wet node
and 48 hull face witnesses. The paired runs took 302.66,
284.82, 62.60 and 58.92 s with peak RSS 208732 KiB. These times include the
independent checks, alternative sections and wall integration.
They do not estimate the cost of a normal DFND query.

The example ran on all four strict captures. Its twelve feature IDs
and access decisions matched the saved results and the captures
remained unchanged. Targeted tests passed for all four constructions,
sections, access, curved boundaries and routes (144) and center volumes
and probe profiles (25). The tests include the two reflected caps
against the original terminal control and rejection of overlapping
assignments and altered wall areas. Ruff passed across the repository.
Mypy passed for the six changed Python files and the configured
Topography surface.

The offline HTML build used the committed sources in `topomt-dev`
with one worker and warnings treated as errors. The navigation check
passed on 643 pages and 330824 local links with notebook execution off.
The four figures and 32 downloads matched their sources
byte for byte. This verifies local delivery only. Full tests, remote
CI and release qualification remain separate. No production code or
default classification changed.

## Larger terminal recess 2026-12-29

The [size control](../../docs/content/benchlab/synthetic/trench_and_recess/larger_terminal.md)
at `579f9bac` tests the existing public classification and measurements.
The [reference](../../devtools/benchlab/larger_terminal_reference.py)
at `09d63f6b` checks four full boxes and six interiors. It also locates
the new center on the original reference. Subsequent radii reuse
the equal-radius power cells with a new proof check. These four
runs took 194.73, 96.15, 36.71 and 34.97 s with peak RSS 152388 KiB.

The [strict replay](../../devtools/benchlab/terminal_recess.py)
at `2618b1eb` uses one worker, SciPy/Qhull and the same isolated
Rust extension as the [lateral study](#lateral-recess-2026-12-29).
Python and Rust agreed on the wet and dry graphs, openings,
registered results and measurements. Each backend checked 413 wet
node witnesses and 48 hull witnesses on the enlarged model. Dry
counts were 656, 679, 714 and 714. The replay checks public fit
bounds at both centers against all atom distances, verifies new
memberships on each input, and compares the terminal graph against
its saved state. The four pairs took 162.24, 131.30, 43.46 and
41.24 s with peak RSS 222128 KiB. Those timings include repeated
verification and multiple queries. The DFND algorithm, attribution,
classification policy and public API are unchanged.

In `MolI_dev@3.14`, 161 targeted tests passed across the three
controls, sections, wall measurements, routes, volume balance,
probe profiles and reader examples. Ruff and format passed on
1612 files. The Topography mypy configuration and local checks on
all six changed Python sources passed. The clean archive of `579f9bac`
passed serial `make html` with `-W --keep-going` in `topomt-dev`.
The offline verifier checked 642 pages and 329,669 local links.
All three figures and 24 downloads matched byte for byte. Export,
build and verification took 150.58 s with peak RSS 538564 KiB.
Notebook execution was off. Full-suite, remote CI and deployment
checks remain separate.

## Lateral recess 2026-12-29

The [lateral study](../../docs/content/benchlab/synthetic/trench_and_recess/lateral.md)
at `19476f1a` contrasts two entrances using the existing route, section,
profile, wall and volume readers. The independent [box and neck](../../devtools/benchlab/lateral_reference.py)
and [straight paths](../../devtools/benchlab/trench_approach.py)
at `ba78d23b` precede the paired [replay](../../devtools/benchlab/terminal_recess.py)
at `039f0bdb`. The input protocol and previous terminal records
are unchanged. Each lateral certificate is checked on its own
model even when the equal-radius power cells can be reused.

Strict Python and Rust used SciPy/Qhull with one worker. Each backend
matched 384 wet node and 48 hull witnesses to the independent reference.
Both returned identical wet and dry records, parent assignments, mouths,
profiles, routes and section results for the same input. Full-dimensional
dry cell counts were 623, 640, 663 and 663. Each open pair also recaptured
the terminal mesh, checked its saved state and tested both approaches
on seven supplied routes per model and backend. Wall support has an
independent geometric check. The area comparison uses overlapping
bounds from the two measured geometries and conservation per site.

The isolated locked Rust library has SHA-256
`5035024c2eed7b8c93896ba0d371f59abe9c0024dc0a240841c1a17e95e05b67`.
At 12, 14, 16 and 17 units of 1/128 nm the paired replays took
156.22, 137.74, 46.21 and 42.56 s. Peak RSS was 215840 KiB. These
include repeated study checks on a shared machine. They do not measure
the latency of a single user query. No change to the method,
classification, attribution or public API was needed.

In `MolI_dev@3.14` the targeted suites passed 124 tests (99 on
the two controls, sections, slabs, routes and reading, then 25 on
volume balance and probe profiles). Ruff and format passed on
1608 files. The Topography mypy configuration and local checks
on the seven changed Python sources passed. A clean archive of
`19476f1a` passed serial `make html` with `-W --keep-going` in
`topomt-dev`. The offline verifier checked 641 pages and 328,514
local links. Both figures and all 16 downloads matched byte for
byte. Export, build and verification took 159.60 s with peak
RSS 539472 KiB. Notebook execution was off. Full-suite, remote
CI and deployment checks remain separate.

## Terminal recess 2026-12-28

The [terminal recess](../../docs/content/benchlab/synthetic/trench_and_recess/index.md)
at `9442032f` checks the existing classification and measurement
contracts, including the [reader example](../../tests/test_terminal_entrance.py).
The [independent records](../../devtools/benchlab/terminal_reference.py)
at `a927a865` hold the full topology proofs and bounded volumes.
The replay identifies the isolated locked Rust extension by SHA-256,
uses SciPy/Qhull and one worker, and compares against strict Python.
The two open cases took 138.47 and 121.04 s per pair, the two
closed cases 43.05 and 39.38 s. Peak RSS was 199992 KiB. These are
study costs with repeated geometry and checks, including all six
partitions with volumes and twelve slab wall queries per backend.
The method, public surface and classification policy are unchanged.

In `MolI_dev@3.14`, 91 tests passed across the reserved geometry,
the reference and paired controls, sections, access, slab boundaries,
volume balance, route clearance and reader examples. Ruff and format
passed on 1603 files. The Topography mypy configuration and local
checks on the five new Python files passed. A clean archive of
`9442032f` passed serial `make html` with `-W --keep-going` in
`topomt-dev`. The offline site check covered 640 pages and 327,358
local links. The study link was present and the figure and eight
downloads matched byte for byte. Export, build and checks took
202.46 s with peak RSS 537428 KiB. Four additional checks now
verify the displayed tables against the stored bounds at `b29f73f7`.
They cover a corrected double rounding at 1.09375 Å. The incremental
build and site verifier passed again, including the corrected
264.113 Å³ cell in HTML. Notebook execution was off. Full-suite,
remote CI and deployment checks remain separate.

## Competing routes 2026-12-28

The [selective closures](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/pass_restrictions.md)
at `fef1e4a9` use the existing public layer and section queries.
Checked the example on the symmetric capture and the distinction
between full public patches and selectively reopened incidences in
BenchLab. The [classification chapter](../../docs/content/dfnd/classification.md#morphological-refinement)
and reader remain applicable. The original family and mouth,
attribution boundary, method, units and public interfaces are unchanged.

In `MolI_dev@3.14`, 81 tests passed across the reference and replay,
original surface and sweep cases, public layers, sections, joint
partitions, wall passes and reader examples. Five additional tests
verify the geometry of the [reserved controls](trench_and_recess_controls.md).
Ruff and formatting passed on 1598 files. The Topography mypy
configuration and local checks on seven Python files passed.

Serial `make html` with `-W --keep-going` in `topomt-dev` used a
fresh archive of `ca9878b2`. The offline verifier checked 639 pages
and 326,211 local links. Verified the study and protocol links and
compared the figure and four downloads byte for byte. Export, build
and checks took 189.83 s with peak RSS 537700 KiB. Notebook execution
was off. The full suite, remote CI and deployment remain separate.

## Access and interior 2026-12-28

The [well ownership](../../docs/content/benchlab/synthetic/matched_well_collar/anchor_ownership.md)
and [shelf entrance](../../docs/content/benchlab/synthetic/surface_shelf_to_core/entrance.md)
studies at `2e7cfff7` use existing strict DFND queries. The
[classification chapter](../../docs/content/dfnd/classification.md#morphological-refinement)
and [feature map](../../docs/content/user/feature_hierarchy_doc.md#can-a-groove-be-a-feature-in-its-own-right)
still apply. The original registered family, selected interior and
point observations remain distinct. No operator, type, promotion
rule, relation or unit changed.

In `MolI_dev@3.14` the two new well suites, the original well
controls and the point access, center volume and radius tree suites
passed 67 tests. The shelf suites and public section partition
checks passed 27. Ruff and formatting passed across the checkout.
The Topography mypy configuration and local checks on the seven
changed Python files passed.

Built a clean Git archive serially in `topomt-dev` with `make html`
and `-W --keep-going`. The offline check covered 637 pages and
323,945 local links. Verified both study links and compared the
plot and seven downloads byte for byte. Export, build and checks
took 174.72 s with peak RSS 534904 KiB. Notebook execution was off.
The full test suite, remote CI and live deployment remain separate.

## Strip coverage 2026-12-28

The [coverage comparison](../../docs/content/benchlab/synthetic/wet_morphology_controls/strip_coverage.md)
at `ea2b1b79` uses the existing strict queries and the
[agreed scope for shape observations](wet_morphology_hierarchy.md).
The method chapter and feature map retain their classification rules.
The three coverage suites, prior morphology, parent and stability
controls and the Topography reader examples passed 65 tests in
`MolI_dev@3.14`. Ruff and formatting passed, as did the Topography
mypy configuration and local checks on seven Python files.

Serial `make html` with `-W --keep-going` from a clean Git archive in
`topomt-dev` passed the offline check of 633 pages and 319,446 local
links. Checked the study link and compared the plot and all seven
downloads byte for byte. Export, build and checks took 196.13 s with
531,308 KiB peak RSS. Notebook execution was off. The full suite,
remote CI and live deployment remain separate.

## Whole and local shapes 2026-12-28

At `d2fc4a39` the [feature map](../../docs/content/user/feature_hierarchy_doc.md#can-a-groove-be-a-feature-in-its-own-right)
and [classification chapter](../../docs/content/dfnd/classification.md#morphological-refinement)
distinguish current local-capacity names, strict access families and
measurements along a stretch of a larger finding. The [hierarchy study](wet_morphology_hierarchy.md)
sets out the accepted questions and independent controls. No new
classification rule or public relation was implemented.

The reader examples, DFND worked examples, parent shape observations
and fold/roof replays passed 45 tests in `MolI_dev@3.14`. A serial
`make html` with `-W --keep-going` on an isolated Git archive in
`topomt-dev` passed the offline check of 631 pages and 317,202 links.
Verified the section anchor from the chapter and both links to BenchLab.
The export, build and checks took 180.50 s with 532,068 KiB peak RSS.
Notebook execution was off. Deployment, the full suite and remote CI
remain separate.

## Folded corner and partial roof 2026-12-27

The [BenchLab page](../../docs/content/benchlab/synthetic/wet_morphology_controls/fold_and_roof_escape.md)
at `dfd3d542` connects a split line, a hidden exit and two enclosed
regions with the [four-control review](notebook_laboratory_checkpoint.md#27-december-2026-four-controls-for-local-shape-and-access).
It uses the existing fit, path and mouth semantics. No method rule
or public type changed.

Built a fresh Git archive in `topomt-dev` with serial `make html`,
`-W --keep-going` and notebook execution off. The offline navigation
check passed 631 pages and 317,196 local links. Checked the link from
the study index and compared the image and three downloads byte for
byte with the archive. Export, build and checks took 204.95 s with
529,724 KiB peak RSS. No deployment or notebook execution.

## Shape and escape 2026-12-27

The [BenchLab study](../../docs/content/benchlab/synthetic/wet_morphology_controls/shape_and_escape.md)
at `e8981c24` shows how to read local fit, route limits and full
exterior incidence together. The [checkpoint](notebook_laboratory_checkpoint.md#27-december-2026-local-shape-and-escape-on-two-open-cuts)
records the validation scope for these first two controls.

Built the archived revision in `topomt-dev` with Sphinx 9.2.0,
serial `make html`, `-W --keep-going` and notebook execution off.
The offline check passed 628 pages and 313,845 local links.
Checked navigation from the case and parent reader, all three
protocols and the enclosed length. The chart and five gzip downloads
matched their tracked sources byte for byte. Build and checks took
162.44 s with 527,784 KiB peak RSS. Deployment and notebook execution
remain separate.

## Areas on a selected section 2026-12-27

The [reader](../../docs/content/user/reading_topography.md#does-a-physical-section-separate-the-passage)
in `d040496f` requests the area of one connected crossing. The
[method](../../docs/content/dfnd/hierarchy_and_paths.md) and
[measurement table](../../docs/content/dfnd/measurements.md) give
its geometry and scope. The tube example ran directly from MyST.
The [BenchLab comparison](../../docs/content/benchlab/synthetic/chamber_with_four_windows/arm_area.md)
in `9d6450b8` gives the independent arc integral, uncertainty rule,
both directions of travel and the competing volumes.

Built archived `9d6450b8` in `topomt-dev` with Sphinx 9.2.0, serial
`make html`, `-W --keep-going` and notebook execution off. The offline
check passed 624 pages and 309,426 local links. Checked navigation
from the case and the preceding study, the protocol, the area table
and the three reader and method references. The chart and both gzip
downloads matched their tracked sources byte for byte. The run took
186.59 s with 527,572 KiB peak RSS. Deployment and a full notebook
run remain separate checks.

## Registered serial chambers 2026-12-27

Source `ae11f54b` documents the [chain registration](../../docs/content/user/reading_topography.md#register-every-room-in-a-chain)
implemented in `76c661cf`. The [BenchLab example](../../docs/content/benchlab/synthetic/two_chamber_tube/axial_chain.md#which-atoms-line-the-two-interior-chambers)
recovers the four contact areas and the four shared lining atoms.
Both examples ran from the actual MyST blocks. All 28 reader and
8 DFND documentation tests passed. Reviewed the feature map, hierarchy,
wall derivation, clipping of the two occupancy integrals and existing
tetrahedron example. The certified pair still has one internal portal.

Built the archived `ae11f54b` sources with Sphinx 9.2.0 in `topomt-dev`,
serial `make html`, `-W --keep-going` and notebook execution off.
The offline site check verified 622 pages and 308,302 local links.
Checked both protocol links, registration and reader navigation,
volume and atomic contact tables. The two earlier downloads and the
new per-site reference matched the tracked archives byte for byte.
The run took 186.63 s with a peak of 524,248 KiB. This checks local
HTML. Site deployment, a full notebook run and installed-package
qualification remain separate.

## Four rooms in series 2026-12-27

Source `d8c54133` adds the [BenchLab study](../../docs/content/benchlab/synthetic/two_chamber_tube/axial_chain.md)
and the [reader query](../../docs/content/user/reading_topography.md#read-several-chambers-in-order).
The [reader tests](../../tests/test_reading_topography.py) executed
both examples. All 27 reader and 8 DFND documentation tests passed.
Reviewed the joint-cut derivation, measurement table, feature map and
the existing tetrahedron example. Its thresholds and interpretation
stay unchanged.

Built the archived documentation sources in the isolated `topomt-dev`
environment with Sphinx 9.2.0, serial `make html` and `-W --keep-going`.
The offline verification passed on 621 pages and 307,196 local links.
Checked the chain and protocol navigation, volume table, reader link
and example. Both downloadable archives matched their source bytes.
Notebook execution was off. These checks cover the local HTML and
the selected Python examples. Deployment and installed delivery
retain separate checks.

## Rectangular throats 2026-12-27

At `060b90a1` the [three tubes](../../docs/content/benchlab/synthetic/two_chamber_tube/rectangular_throats.md)
show the single-throat registration and the middle extent available
on a three-room parent. Both paths through the printed Python example
ran from source. The fresh `topomt-dev` build used Sphinx 9.2.0,
`make html` with one worker and `-W --keep-going`. The offline check
counted 619 HTML pages and validated 304,996 local links with notebook
execution off. The study and protocol links, table, equation and example
rendered. The two downloads matched the source bytes. This qualifies
the local BenchLab page and leaves public admission unchanged.

## Staggered walls 2026-12-27

At `8349049c` the [BenchLab study](../../docs/content/benchlab/synthetic/chamber_with_four_windows/staggered_window.md)
compares the independently derived minimum of free section area,
the limiting sphere radius along the axis and four competing volumes.
A fresh single-worker `make html` in `topomt-dev` with Sphinx 9.2.0
and `-W --keep-going` passed. With notebooks disabled, the offline
site check counted 617 HTML pages and validated 302,806 local links.
The generated page includes the equations, reference volume and
protocol link. The case index links to the study. All three downloads
matched their source bytes. This check covers the local documentation.
The public operators and registration rules are unchanged.

## Interval localization 2026-12-27

At `f4b37578` the [interval search](../../docs/content/benchlab/synthetic/chamber_with_four_windows/window_localization.md)
documents the scope of the proof and the unresolved controls. A clean
single-worker `make html` from `topomt-dev` using Sphinx 9.2.0 with
`-W --keep-going` passed. The offline site check counted 615 HTML
pages and validated 301,697 local links with notebook execution off.
The section table and links from the study and to the protocol rendered.
The downloaded locations matched the frozen source byte for byte.
This is local BenchLab evidence. Public DFND behavior is unchanged.

## Chamber window transfer 2026-12-27

At `14158ee6` the [four-window study](../../docs/content/benchlab/synthetic/chamber_with_four_windows/window_transition.md)
links the frozen protocol, both profile decisions and the independent
checks on each arm. A fresh single-worker `make html` with Sphinx 9.2.0
from `topomt-dev` and `-W --keep-going` passed. The offline site check
found 613 HTML pages and validated 300,592 local links with notebook
execution disabled. The study link, protocol link and reported disputed
fraction rendered. All three HTML downloads matched their source bytes.
No live deployment or change to the DFND operators was involved.

## Probe reach on an aligned pose 2026-12-27

At `c3fecd88` the [reader](../../docs/content/user/reading_topography.md#which-pocket-reaches-each-part-of-a-pose)
executes the two-pocket example. The [method](../../docs/content/dfnd/measurements.md#probe-reach-on-an-aligned-pose)
distinguishes coverage of the pose, occupancy of a resident region and
passage of a probe center. The [mixed controls](pose_reach_mixed.md#public-reach-query)
check the four-part balance and common uncertainty. The original DFND
construction, carrier classification and worked tetrahedron remain unchanged.

The reader and method tests passed (34 tests). The serial strict build
from the complete export of `c3fecd88` used Sphinx 9.2.0 in `topomt-dev`.
The verifier checked 611 HTML pages and 299,486 local links, including
both new sections. The build and checks took 138.28 s with 523,540 KiB
peak RSS. Notebook execution was off. No website deployment.

## Limiting atoms on a supplied path 2026-12-26

At `c0faadc9` the [tube example](../../docs/content/user/reading_topography.md#which-atoms-limit-the-journey)
uses the public profile and labels each atomic ring. The [measurement](../../docs/content/dfnd/measurements.md#limiting-atoms-along-a-route)
defines tied length, separate visits, coverage and unresolved events.
The fixed-probe wall and the regular tetrahedron's clearance derivation
retain their original meanings. Parent formation and promotion are unchanged.

The reader and book examples passed 34 tests in `MolI_dev@3.14`.
Using the complete export and serial strict build recipe below,
Sphinx 9.2.0 in `topomt-dev` built 611 HTML pages. The offline check of 299,475
local links passed. Both the method section and the example were
present in HTML. Build and verification took 192.52 s with 520,728 KiB
peak RSS. Notebook execution was off. No site was deployed.

## Molecular input order 2026-12-26

The [mapping section](../../docs/content/dfnd/results_and_provenance.md#snapshot-and-source-mapping)
and [algorithm](../../docs/content/dfnd/appendices/algorithm.md#input-and-geometry)
distinguish a requested selection, the resolved molecular axis and
explicit array order. The [worked tetrahedron](../../docs/content/dfnd/worked_tetrahedron.md#follow-a-public-finding-back-to-its-support)
executes the inverse mapping on two source indices. No change to
residence, passage, the role of the probe or the promotion policy.

At `8f72af51` the source examples passed with `MolI_dev@3.14`.
Built from a disposable export of `docs`, `topomt/data` and
`devguide/evidence` using this checkout on `PYTHONPATH`. The first
export of `docs` alone lacked 55 downloads. The complete export
passed `make html SPHINXOPTS="-j 1 -W -q --keep-going"` with Sphinx
9.2.0 in `topomt-dev` and notebook execution off. The offline site
verifier checked 611 pages and 299,465 links. Confirmed the rendered
source-order text. Combined build and verification peaked at 520,352
KiB. This is a source build with no deployment.

## Chamber occupancy and prepared poses 2026-12-26

At `796d64328683b20ccd89522e8f8b0c58fb46898c` the
[worked reader](../../docs/content/user/reading_topography.md#how-does-a-pose-divide-between-chambers)
places a sphere in the left chamber, on the cut and in the right chamber.
The [measurements chapter](../../docs/content/dfnd/measurements.md#pose-contacts-and-occupied-volume)
and [BenchLab](../../docs/content/benchlab/synthetic/two_chamber_tube/chamber_atom_roles.md#how-the-cut-and-the-mesh-affect-occupancy)
distinguish a carrier split by a plane, a carrier shared by two wet
components and a denominator changed by dry support.

Used a clean, disposable local copy and a single
`setuptools.build_meta.build_wheel` call in `topomt-dev`. Installed
`topomt-0.5.0+1186.g796d6432-py3-none-any.whl`, SHA-256
`e04dae9b488f523ff454caa34af1ba558a6cafe94e6f06b0b604cd644ddcb18d`,
with `--no-index --no-deps --no-compile` in an isolated target. The six
changed runtime files matched their source bytes. Checked every loaded
path before and after the [installed tests](notebook_laboratory_checkpoint.md#26-december-2026-chamber-occupancy-repeated-poses-and-group-polarity).

Sphinx 9.2.0 loaded the wheel and passed `-b html -j 1 -W -q --keep-going`
with notebook execution off in 123.94 s, peak RSS 520,924 KiB. The
offline site verifier checked 611 pages and 299,464 local links. The
chamber example anchor was present and the downloaded `wall_sites.py`
matched the source. The installed test ran the new Python reader block.
Live deployment and full notebook execution remain separate.

## Wall patches and pose evaluations 2026-12-26

At `04efd3e1` the [reader](../../docs/content/user/reading_topography.md#do-the-atoms-form-one-patch)
and [measurement chapter](../../docs/content/dfnd/measurements.md#connected-wall-patches)
follow the same [tube](../../docs/content/benchlab/synthetic/two_chamber_tube/chamber_atom_roles.md#same-area-different-connectivity).
The [wheel checks](notebook_laboratory_checkpoint.md#26-december-2026-chemistry-connected-patches-and-aligned-poses)
execute both reader blocks. The full-graph chemical example runs with
both nm and pm defaults and includes selection, source verification and
the completed reduction. The downloadable Python file matched the tested bytes.

Sphinx 9.2.0 loaded the wheel in a disposable local checkout using
`topomt-dev`, `-b html -j 1 -W -q --keep-going` and notebook execution
off. It passed in 93.82 s with 520,452 KiB peak RSS. The offline site
verifier checked 611 pages and 299,455 local links. Confirmed the four
new reader and method headings in the rendered HTML. No deployment.

## Wall composition 2026-12-26

The [measurement chapter](../../docs/content/dfnd/measurements.md#wall-composition)
and [reader example](../../docs/content/user/reading_topography.md#what-fraction-of-the-wall-do-these-atoms-present)
use the [profile](feature_wall_areas.md#composition-on-the-measured-wall)
at `fbaea611`. The [installed panel](notebook_laboratory_checkpoint.md#26-december-2026-wall-composition-on-registered-features)
executed the examples, including the optional MolSysMT chemical input.

On Ixtlilton the first partial checkout omitted three historical downloads
and the build reached its 95 CPU-second limit. Restored the exact tracked
files from the same commit in scratch. The fresh strict Sphinx 9.2.0
build used `topomt-dev` for documentation tools, the candidate wheel,
`-j 1 -W -q --keep-going`, notebook execution off and a 165 CPU-second
limit. It passed in 122.46 s with 520,060 KiB peak RSS. The downloadable
`wall_sites.py` matched the tested file byte for byte. The site verifier
checked 611 pages and 299,434 local links. No deployment.

## Passage and confinement — 2026-12-16

Source `fd156373992ed6afe1bf4b1bcf226bf838fbb890` under [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180).
The [reader](../../docs/content/user/reading_topography.md#can-the-probe-cross-a-lattice)
inspects both partial lattices. The [classification chapter](../../docs/content/dfnd/classification.md#passage-and-confinement)
and [exterior chapter](../../docs/content/dfnd/exterior_and_boundaries.md)
separate boundary identity, classification and route evidence.
The [new study](../../docs/content/benchlab/synthetic/simple_cubic_lattice/index.md)
and [working checkpoint](notebook_laboratory_checkpoint.md#where-to-resume-implementation)
record the exact control and reproduction. The worked tetrahedron
keeps its original local-capacity result. The strict parent still
retains four physical openings at 1.2 Å.

On Ixtlilton in `MolI_dev@3.14` the two serial runs below passed
108 and 24 tests. Used one CPU, one numerical thread and a 2 GiB
address-space limit per process. The Rust companion used the offline
locked release build described below, with one build job. Peak RSS
for the larger test run was 485688 KiB.

```bash
python -m pytest --receptor=llm -p no:cacheprovider \
  tests/test_boundary_passage.py tests/test_reading_topography.py \
  tests/test_feature_depth_profile.py tests/test_dfnd_documentation.py \
  tests/test_dfnd_{classify,boundary,shared_faces}.py tests/test_benchlab_reader.py \
  tests/test_{reporting_protocol,comparative_findings}.py
python -m pytest --receptor=llm -p no:cacheprovider \
  tests/test_lattice_exposure.py tests/test_local_exit_study.py
```

Both notebooks ran in separate local Jupyter kernels. Sphinx built
with `-j 1 -W -q --keep-going` using temporary imports for missing
documentation dependencies as below. The site check verified 472 pages
and 171451 local links. The four downloads matched the original bytes.
Ruff lint and formatting passed on eight files. Scoped mypy with
`--check-untyped-defs --follow-imports=skip --ignore-missing-imports`
passed on seven. The 47 diagnostics in `components.py` exactly matched
`5782049` including line numbers. Executable statements in the four
library files were unchanged. This direct push defers the full suite,
installed artifacts and platform matrix to the [regular validation checkpoint](../forgejo_receiving_2026_11_20.md).
No deployment or release qualification.

## Strict contacts and two dry depths — 2026-12-15

Implementation and public book at `0c9f93c422236fd643439c32c223023a6e402464`,
under [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180).
The [method contract](strict_contact_contract.md) records the reasoning,
alternate triangulations, limiting atom contact and remaining work.
The [dry chapter](../../docs/content/dfnd/dry_topography.md#read-the-two-depths)
uses the bundled parallel passages at 3 Å. One bank has 28 solid cells,
24 blocked hull contacts and no wet depth reference. The test repeats at
1.4 Å on the same network, preserving the policy. The
[measurement chapter](../../docs/content/dfnd/measurements.md#when-the-body-crosses-a-blocked-face)
distinguishes the reach targets from the older volume proxy. The local
capacity derivation and [worked example](../../docs/content/dfnd/worked_tetrahedron.md)
keep the original defaults.

Ixtlilton, `MolI_dev@3.14`, one CPU, single-threaded numerical libraries,
5 GiB address-space limit per process. Built the companion from
`devtools/benchlab/rust_clipping` with Cargo offline and locked,
release mode, one job, `extension-module,abi3-py311`. Loaded the shared
object in a temporary package. Both clipping backends were present.
The passage depth and body replay uses Python. The pyramid tests
select both backends. The selected source checks ran as follows.

```bash
python -m pytest -p no:cacheprovider -o addopts='' -q -rs --tb=short \
  tests/test_dfnd_contact_{controls,review}.py tests/test_dfnd_graph_contract.py \
  tests/test_dfnd_{shared_faces,native_backend,query_contract,query_gateway}.py \
  tests/test_dfnd_{boundary,classify,documentation}.py tests/test_reading_topography.py \
  tests/test_passage_banks.py \
  tests/test_scientific_attribution.py::test_cached_dfnd_query_retains_mesh_references_without_claiming_qhull_execution \
  tests/test_reporting_protocol.py tests/test_comparative_findings.py
```

173 passed, one pre-existing skip for the missing end-to-end
`nonresident_passage` fixture. Process elapsed time 133.28 s, peak RSS
500952 KiB. Repository Ruff and formatting passed, as did both offline
indexes. Bounded mypy with `--check-untyped-defs --follow-imports=skip
--ignore-missing-imports` passed on seven files including both new
modules. A comparison against `5ff4aec` with the same flags on modified
Python files found 93 earlier diagnostics and 81 remaining in
`components.py`, `graph.py` and `region_graph.py`, with no added diagnostic
after ignoring line numbers. Full typing remains open.

Built HTML with `make -C docs html BUILDDIR=<scratch> SPHINXOPTS="-j 1 -W -q --keep-going"`.
The active environment lacks several Sphinx extensions. Exposing the
whole auxiliary prefix selected an older MolSysMT reader that failed on
the bundled PDB. Restrict temporary import paths to missing documentation
dependencies from `topomt-dev`, including BibTeX, MyST-NB, the theme
and their dependencies. Verify both TopoMT and MolSysMT resolve to the
active development clones. The clean repeat passed, including
`devtools/docs_site.py` (461 pages and 162578 local links, notebooks off)
and separate execution of the new Python example. The site build took
62.30 s and peaked at 422544 KiB. Retired temporary builds and import
paths. The [regular validation checkpoint](../forgejo_receiving_2026_11_20.md)
retains the full suite, package and platform checks. No live deployment.

## Feature depth and physical openings — 2026-12-14

The [public example](../../docs/content/user/reading_topography.md#how-deep-is-a-pocket-and-what-if-there-is-no-exit)
exercises all three parents in the two-shell result. The [component chapter](../../docs/content/dfnd/component_analysis.md)
explains the link to the original bottom-up calculation. The
[depth controls](../../tests/test_feature_depth_profile.py) cover
undefined depth, several deepest regions, registered and unregistered
openings, source support, selection, units and attribution. The
existing classification and capacity derivations remain unchanged.

## Where the Y-junction estimate lands — 2026-12-07

The [public channel example](../../docs/content/user/reading_topography.md#which-exit-can-a-walker-reach-from-here)
exercises the on-demand hop and first-exit fields. The
[terminal-length notebook](../../docs/content/benchlab/synthetic/branched_tube_y/graph_arms.ipynb)
compares a three-mouth and a two-mouth channel. The independently specified
[directed walk](../../docs/content/benchlab/synthetic/branched_tube_y/outward_walk_v1/protocol.md)
adds exact success and trap fractions, integer sample counts and all sampled
successful routes. The [channel profile tests](../../tests/test_channel_mouth_profile.py)
and [directed-walk controls](../../tests/test_outward_walk.py) exercise
both ensembles. In `MolI_dev@3.14` on Ixtlilton, 100 distinct selected tests
passed, including the Python and Rust graph replays. A fresh kernel ran
the four terminal-length notebook cells using its downloaded JSON. The
single-worker strict HTML build preserved the notebook and three new
data downloads byte for byte. Installed-package and supported-Python
coverage retain their separate checkpoint.

The [depth-profile notebook](../../docs/content/benchlab/synthetic/branched_tube_y/profiles.ipynb)
compares shortest distances, competing exits and disjoint accessible volumes
on the same frozen Y. It includes four equilibrium profiles, source-specific
excursion visits and the effect of grouping 85 regions into 71 connected
nearest-depth groups. The independent whole-hull integral and the sphere-octant
control exercise the volumes used in the logarithms.
[Volume guard and acceptance criteria](../archive/dfnd_probe_configurational_weights.md#configurational-weights-on-the-three-arm-tube)

The Y volume and graph checks, earlier Python and Rust replays, public
reader, DFND book and governance checks passed together (52 selected
tests). A separate kernel executed the four profile cells from the
downloadable JSON. The volume replay reproduced its SHA-256
`7801014a1bc1f1c7222e897942eb48e5788f5d8b49641635b2d493e5998950b0`.

The subsequent [first-exit notebook](../../docs/content/benchlab/synthetic/branched_tube_y/first_exit.ipynb)
reads the frozen region walks and their connected depth groups. At the
Y origin its three exit fractions are close. At the independent distal
positions each arm strongly favors its own mouth. Ideal trees of equal and
unequal arm length explain why the entropy maximum alone cannot define
a branch. The [regressions](../../tests/test_junction_walk.py) check the
analytic probabilities, the directed fronts, the independent propagation
and the effect of grouping. [Kinetics record and scope](../archive/dfnd_patch_first_passage.md#first-exit-fields-on-the-y-and-bend)

In `MolI_dev@3.14` on Ixtlilton, 66 distinct selected source tests passed,
including the two original backend replays and seven walk controls. Ruff
and the targeted mypy check passed. A fresh kernel ran the five cells with
only the downloaded protocol and results. The strict single-worker HTML
build preserved the notebook, protocol, results and figure byte for byte.
The [component checkpoint](../pending_proposals/track_python_matrix_evidence.md)
retains installation and supported-Python coverage.

The [depth chapter](../../docs/content/dfnd/hierarchy_and_paths.md#topological-depth)
links to the [executed Y and bent-tube notebook](../../docs/content/benchlab/synthetic/branched_tube_y/junction.ipynb).
The projected paths in its figure come from independent all-atom checks.
The positions and per-opening hop counts come from the finite strict DFN.
Both backends put the three Y openings in one channel at 2.4 Å. The free
position selected by the hop estimator is 4.445 Å from the construction
origin, beyond the frozen 2.5 Å tolerance. On the bend at 1.4 Å, two
terminal arms belong to the channel and the third opening to a separate pocket.

The [junction tests](../../tests/test_junction_study.py) check both backends
against the same observations, including the failure. The [open study](../pending_proposals/dfnd_channel_junctions.md#frozen-y-localization-experiment-2026-12-07)
retains the protocol, independent certificate and interpretation for #179.
The five notebook code cells ran from a directory containing just the
downloadable notebook and its three JSON inputs. The reader needs no
installed native backend to inspect this stored experiment.

On Ixtlilton the serial source check in `MolI_dev@3.14` passed 81 selected
tests. They cover the junction measurements, anchor and wall controls,
attribution, public reading and documentation. The Rust extension had the
same SHA-256 as the local-exit run below. Ruff, the local type check, the
report index and the comparative-findings register passed. The strict HTML
build preserved the notebook, three data files and figure byte for byte.
Installation and the supported-Python matrix retain their [separate checkpoint](../pending_proposals/track_python_matrix_evidence.md).

## Measuring local escape and lateral enclosure — 2026-12-07

The [classification chapter](../../docs/content/dfnd/classification.md#the-native-signature)
links to the [local-exit study](../../docs/content/benchlab/synthetic/local_exits_and_walls.md).
The downloadable notebook reads individual station positions, atom contacts
and opening patches. The [tests](../../tests/test_local_exit_study.py) compare
both strict backends to the independent tube wall cover, continuous groove
prism and the opening witnesses of both cubic lattices. Each backend checks
the tube's frozen radii and the separate molecular-reader result.

On Ixtlilton, the one-CPU source check in `MolI_dev@3.14` passed 111
selected tests covering the measurements, anchor and volume studies,
public reading, attribution, documentation and reporting. The optional
Rust extension used for the second replay had SHA-256
`98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2`.
Ruff and the local mypy check passed. A fresh kernel executed the four
notebook code cells from the downloaded file layout. The strict single-worker
HTML build preserved the notebook, three data files and figure byte for byte.
The supported-Python and installation matrix follows the
[component qualification checkpoint](../pending_proposals/track_python_matrix_evidence.md).

## Following chambers across probe radii — 2026-12-07

The [unequal-neck case](../../docs/content/benchlab/synthetic/chamber_with_unequal_necks/index.md)
and the scale chapter show how to read a reachable-volume measurement from
one named entrance. Its two notebooks expose the axial clearance, the
two spatially located necks and the four section volumes. The
[case tests](../../tests/test_unequal_necks.py) check the analytical barriers,
two distinct full-hull windows, both strict backends, the independently
bounded volumes and each entrance's newly habitable and previously fitting gains.

The [volume notebook](../../docs/content/benchlab/synthetic/shell_with_opening/access_volumes.ipynb)
uses the same shell branch to compare reaching the chamber center with reaching
a mouth. The [scale chapter](../../docs/content/dfnd/scale_and_dynamics.md#how-much-space-becomes-reachable)
introduces both volume gains and links to the measured sections. The
[volume tests](../../tests/test_probe_access_volumes.py) cover the saved
measurements, native incidence, independent analytic controls and the
full-interval enclosure proof.

The [probe-scale chapter](../../docs/content/dfnd/scale_and_dynamics.md#follow-a-chamber-across-probe-radii)
uses the [two-chamber tube](../../docs/content/benchlab/synthetic/two_chamber_tube/index.md)
and the sealed dumbbell to distinguish an interior join from access to a
hull opening. The tube's `system.ipynb` replays the independent whole-hull
partition. Its `dfnd.ipynb` follows both chambers on the available strict
backends. The [sampled tree regressions](../../tests/test_probe_radius_tree.py)
also check contact, one-sided bounds, ambiguous membership and a traversable
detour. The measured stage belongs to the static BenchLab study.

## Reading a Topography result — 2026-12-05

The [channel tutorial](../../docs/content/user/reading_topography.md) runs the shared-face query on the distributed 42-atom tube and recovers each terminal mouth through the registry. The [feature map](../../docs/content/user/feature_hierarchy_doc.md) describes type refinements, source support, relations and detector availability. The [evidence guide](../../docs/content/user/interpreting_results.md) reads the saved 1TCD CASTp measurement and contrasts reporting-filter and physical-exclusion outcomes on the opened shell. The original BenchLab controls and frozen observations remain the evidence for those case statements.

The [reader regression](../../tests/test_reading_topography.py) executes the Python examples, identifies both terminal rings, checks the opened-shell contrast, tests the ridge/crest distinction and checks catalogue coverage. The [site verifier](../../devtools/docs_site.py) checks the public routes, figure, older catalogue bookmarks and local links after a strict Sphinx build. The [design archive](../design_archive/README.md) preserves the earlier vocabulary and proposed hierarchies.

## Canonical analytic task execution — 2026-11-15

The [validation chapter](../../docs/content/dfnd/validation_and_scope.md) and
[BenchLab report](../../docs/content/benchlab/synthetic/reference_validator_report.md#reference-validator-parallel-analytic)
now describe the scoped S7 serial/two-worker receiving, explicit recovery trust
boundary and separate arithmetic/full-workflow timing. Twenty-five analytic
controls and three original 1.4 Å Models preserve every mathematical field of
the earlier exact result. No DFND operator, query, catalog promotion, units,
physical interpretation or worked-example input changes. Full parallel-panel,
native #181/#180/#184/#188 and public/installed #16 retain their own gates.

## Reference construction recovery — 2026-11-15

The [BenchLab report](../../docs/content/benchlab/synthetic/reference_validator_report.md#reference-validator-resume)
now explains the scoped one/two-worker checkpoint/resume receiving and retains
its source/resource evidence. Complete proofs match the original serial inputs;
no DFND operator, query, promotion, measurement or worked-example input changes.
The method book's nineteen-profile serial precision and native/public scope
remain unchanged. Full parallel-panel, S7 analytic integration, #181/#180/#184/
#188 and installed #16 retain their separate gates.

## Independent original-volume precision — 2026-11-15

The validation chapter now links the [new validator receiving](../../docs/content/benchlab/synthetic/reference_validator_report.md#reference-validator-edge-volumes):
all nineteen original k=24 total/per-region requests pass, including sixteen
positive regions and six exact zeros. The text distinguishes numerical error
bounds on the frozen Model from input/model uncertainty. Earlier failed range/
box integrals retain their own method/source scope. No native DFND operator,
query, promotion, measurement or worked-example input changes. #181/#180/#184/
#188, broader native receiving and public/installed admission remain separate.


## Later runtime deliveries — 2026-11-10

The original sections below retain their dated source scope. Bounded physical
refinement is resolved under #151 at `4fc2353`; the small-probe shell now has
an independent 13-patch reference, and both shells have 0.005 Å origin-access
brackets. Volume precision is corrected under #75 at `b7b5a60`, with boundary-
safe conditional intervals, honest quadrature states and matched three-case
receiving. See [the resolved report](../archive/dfnd_volume_precision_claims.md),
[volume definitions](../../docs/content/dfnd/measurements.md), updated conditional
properties and the worked tetrahedron. The later public/support receiving at
`80855e5` separates residence/component-side neighbor filters, corrects beach
proxy/contact/bank interpretation and records unavailable public persistence/
participant roles; its method example is executed. Current v2 reader/publication
evidence is linked from the laboratory checkpoint. Wider #76/#60/#61 and installed #16/#58
remain separate; historical pending statements below are not current findings.

## Six-case receiving and local-capacity explanation — 2026-11-12

The [joint review](../../docs/content/benchlab/synthetic/six_case_review.md)
records 19 source-bound public profiles at `1510e00`, with original references
and evidence preserved. The local-capacity chapter now links the all-atom
stored-center diagnosis: nonlocal atoms block the two tube exclusion profiles'
31 resident centers despite correctly recomputed four-atom values. Point checks
do not prove complete carrier exclusion, connectivity or solver completeness;
the independent covers retain their role. No mathematical operator or public
promotion changed. #181 owns the next physical-qualification decision;
#180/#184/#188/#76 and broader public/installed gates remain separate.

## Audit-driven correction and reader pass — #173

Completion follow-up after `fc45997`: remaining zero-native-wall/fully-permeable
developer wording and the unqualified one-link assertion are corrected, and
ideal local capacity-state formulas are distinguished from actual owner
admission. The raw residence record is now explicitly a per-component resident
aggregate, with connectors separate; it is not a resident-only connected-subset
enumeration. The existing shell chapter/guard recovers and checks that record.
No runtime algorithm or physical boundary refinement changed.

The book retains 21 pages. The landing now opens with fitting versus entry,
an existing atomic-geometry picture and public/native/developing availability.
The worked tetrahedron shows predictions and the stored three-probe visual
before optional execution; critical physical-boundary qualifications remain
beside the 1.2 Å interpretation. No scientific artifact or geometry was added.

The network/local-capacity/dry chapters and pseudocode now distinguish shared
capacity, incidence-specific apex flags and both-sided adjacency. A new
downloadable `closed_shell.py` restores/checks the frozen input and supports
executed chapter inspections of a mixed-admission face and the many-cell public
carrier centroid. Operator defaults, interface/reporting scope, secondary
skeletons and unambiguous hierarchy notation complete the advanced reference.
Developer contracts and source comments/docstrings are reconciled with the
current account; physical/numerical decisions remain with #75/#76/#151 and
public adoption with #60/#61. The audit's dated F1–F7 history is preserved with
a prominent documentary disposition map.

The new documentation guard started red (2 failed / 4 passed). Its final six
tests execute both downloadable examples and actual public-inspection snippets.
The full focused receiving/certificate/report panel gives **68 passed, 7 xfailed**,
10.52 s test time / 12.91 s process wall time, peak RSS 314.8 MiB. Seven narrowly
declared #151 missing-view targets remain unimplemented; historical frozen
scientific files retain their bytes. Checks are source-workspace Python 3.14,
not installed/matrix, live-site deployment or biological qualification.

Execution was sequential, one CPU/numerical thread, 6 GiB address-space and
60–120 s CPU limits. Available RAM was about 53.3 GiB with zero memory PSI/no
active swapping; sampled CPU activity left about half the machine idle. Slurm
remains unavailable to this session (no allocation claimed). Raw receipts and
HTML are in `.cache/dfnd-173/`.

Fresh complete HTML: exit 0, 9.68 s, peak RSS 274.8 MiB; a final incremental
render receives the sampling-cutoff clarification. All **1,920 local book
links/assets/anchors** pass, including both downloadable scripts with bytes
identical to their tested sources. The 21 pages have zero own warnings; the
eleven prior project warnings remain #64. Forty-one local links in the audit,
checkpoint and archived record resolve, and their standalone MyST renders are
clean. Source/default checks and the six-question introductory-reader review
receive F1–F7 without claiming an observed user study.

Ruff check/format pass for seven changed Python sources. Scoped mypy passes
the new example and revised documentation tests. AST comparison, ignoring only
docstrings/comments, confirms identical executable semantics for `api`,
`classify`, `components`, `graph` and `output_status`; historical BenchLab bytes
are unchanged. Final archived-lifecycle checks give 16 passed and indexes are
current. Live comparative readback retains the same two current findings and
open #75/#151: developer prose is corrected, but their numerical/physical
limitations are not resolved. No remote CI, installed release or deployment
result is inferred from the maintainer-authorized skipped incremental push.

## Post-delivery reader/source review — #172, 2026-11-09

The follow-up review under [#172](https://github.com/uibcdf/topomt/issues/172)
examined every chapter against the source and original proposal. The fourteen
chapters and formal reference already covered the principal scientific topics;
the gaps were foundational explanation, reconstructable descriptors and reader
continuity. The refinement retains the original **21-page** organization.

- Geometry now defines ordinary Voronoi cells and the empty-circumsphere
  condition, distinguishes centers from atomic balls, and compares additive
  clearance with power distance using an explicit unequal-radius example.
  Definitions were checked against the official SciPy tutorial and CGAL manual;
  CGAL is a reference, not a new dependency or runtime backend.
- A fourth generated SVG walks through an abstract multi-cell graph before and
  after removing OCEAN. The narrative compares resident regions, connectors,
  `resident_only` and `min_size`, whose current count includes transit cells.
  This is a policy illustration, not a new geometric certificate or BenchLab case.
- Classification now specifies the actual morphology record, unweighted PCA
  formula and degeneracy rule, no-mouth/diagnostic fallbacks, confidence and
  marginality bands. The hierarchy chapter defines the depth-wise access fit
  and provisional funnel thresholds. Stored `enclosable` is explained as a
  current-support descriptor, not a proved future region history.
- Gate threshold tests are now explicitly separated from post-intrusion-policy
  admission and actual transit edges. Numerical marginality uses the recorded
  absolute capacity margin even if policy blocks a face. Measurements show the
  Monte Carlo estimate/error formula, including its known endpoint problem.
- A shorter introductory route starts with the worked example; a question-to-
  chapter table and six expandable answers support deeper reading. Downloads
  now show the exact script/input-directory layout. The executed Void inspection
  demonstrates unavailable mouth/occlusion/PCA/funnel values without replacing
  them with zeros.

These changes describe the existing scientific implementation; none changes a
kernel, catalog threshold, physical interpretation claim or current finding
status. Existing #151/#76/#75/#60/#61 scopes remain unchanged. No new empirical
advantage or limitation was registered and no frozen scientific artifact was
modified. The original delivery/check receipts below remain dated history.

Review receipts live in `.cache/dfnd-documentation-review/`. The strengthened
inline-reader guard first failed with the missing `metrics` observation, then
all four documentation tests passed. The downloadable script was also copied
from the built HTML into the documented directory layout and its actual command
returned Percolating/Void/empty at the three adopted probes. All four SVGs
regenerate byte-for-byte; the three original figures retain their bytes. The
new graph figure was visually inspected.

Fresh complete Sphinx build: exit 0, one worker, 10.07 s, peak RSS 275.1 MiB.
All 21 pages and **1,872 local links/assets/anchors** pass the rendered audit;
all six answer dropdowns render. There are zero warnings in the DFND section
and the same eleven pre-existing whole-site warnings owned by #64. Ruff check,
format check and local mypy pass for the two changed Python sources.

The focused receiving/certificate/documentation/reporting/comparative panel gives
**66 passed, 7 xfailed**, 10.64 s test time / 12.93 s process wall time, peak RSS
313.0 MiB. Expected failures remain the narrowly declared #151 missing physical
views; every executable documentation guard passes. The panel also protects
the 161 frozen scientific files. The review's resolved record is
[archived under #172](../archive/dfnd_documentation_review.md).

Executions remain sequential, one CPU/numerical thread, with 6 GiB address-space
and 60–120 s CPU limits. Live preflight found about 56.7 GiB available of
60.5 GiB physical RAM, zero memory PSI and no active swapping in the sampled
interval. No Slurm allocation was present; the prior socket-unavailable check
still limits this session. Free resources were not considered reserved.

### First-delivery evidence follows

The counts, measurements and scope below describe the original #170 delivery,
before the reader/source refinement above.

## Delivered reader path

- Four navigation parts contain fourteen authored chapters: foundations/design;
  construction of topography; quantification/changing systems; reliability/scope.
- Four appendices provide notation, clearance derivations, conditional
  properties/proof scope and the executed algorithm's pseudocode.
- A complete tetrahedron input-to-Topography example, bibliography and landing
  page bring the section to **21 rendered pages**, about 12,400 prose words.
- Three deterministic SVG teaching figures illustrate the pipeline, probe-center
  geometry and three persistence axes. The fourth reused figure is canonical
  BenchLab boundary evidence, linked without copying or modifying its bytes.
- Main navigation and the User guide, BenchLab, tetrahedron unit and public
  developer guide link the section. No empty future pages were added.

## Scientific/editorial receiving

The account separates admissible center placement, exterior reachability and
finite-region segmentation. It explains ordinary Delaunay/local-capacity graph
decomposition independently of the historical weighted-alpha/directed-flow
proposal, gives the rationale/assumptions of the chosen operators, and separates
formal reference properties from numerical or physical guarantees.

Native links, physical hull patches and public Mouth promotion retain distinct
meanings. Dry banks, relief segmentation and molecular participants/interfaces
have separate chapters. Capacity/probe/temporal persistence, actual skeleton
objectives, existing matching/track helpers and their limits are explicit.
Measurement support, obstacle lists, units, numerical error and biological
interpretation remain distinct. Native neighbor helpers are not advertised as
transit-edge traversal.

No kernel, classifier, provider route or scientific default changed. The public
boundary and volume explanations link the current #151/#75 records; neither is
resolved by the book. #76/#60/#61 and source/public qualification #16 retain
their separate scopes. Current finding cards/hub and local records receive the
new documentary navigation without changing historical scientific artifacts.

## Executable worked example

`docs/content/dfnd/examples/tetrahedron.py` restores the full-precision frozen
quantity records after loading dummy carbon topology, verifies JSON SHA-256 and
assigned radii, and checks the retained `vdw` default. It runs three actual
public-dispatcher queries with explicit units/policies. The CLI returns:

```text
1.2 angstrom: ['percolating']
1.4 angstrom: ['void']
1.7 angstrom: []
```

`tests/test_dfnd_documentation.py` was written first: three initial missing-source
failures precede implementation. Its final guards compare capacities against
independent regular-simplex formulas under nm/pm policies, verify native/public
support and source mapping, demonstrate mesh reuse without mutating the earlier
Topography, and reject modified frozen input. The example has no private/test
imports, provider submission or new protein/geometry acquisition.

The initial example also exposed the existing explicit `radii_model` dispatcher
warning, independently tracked in [#171](https://github.com/uibcdf/topomt/issues/171).
That initial delivery used and verified the default while preserving inner
radius-model validation. **Follow-up, 2026-11-11:** the dispatcher now has its
own adapter, with valid/invalid and nm/pm geometry guards. The maintained example
explicitly selects and verifies `radii_model='vdw'`; see the
[resolved report](../archive/dfnd_radius_model_dispatch.md). The scientific
default and frozen BenchLab captures are unchanged.

## Documentation and code checks

- Complete fresh Sphinx HTML build: **exit 0**, one worker, 10.03 s wall time,
  peak RSS 274 MiB. All 21 section pages render, including four selected primary
  bibliography entries and the downloadable/literal-included example.
- All **1,422** local links/assets/anchors in those rendered pages were checked;
  main-navigation entry is present and the section has **zero own warnings**.
- The whole project emits eleven pre-existing warnings: old notebook H2 headings,
  missing API index/toctree inclusion, an old transition, an installation link
  and an unavailable PlantUML command in an old page. This delivery does not
  silently qualify a warning-free whole site. Existing cleanup remains
  [#64](https://github.com/uibcdf/topomt/issues/64); live deployment is #18.
- Ruff check and format check pass repository-wide (564 files at this stage).
  Local mypy passes the three new Python sources (example, figure generator,
  example regression). Whitespace checks pass.
- The final focused panel gives **66 passed, 7 xfailed**, 12.02 s wall time,
  peak RSS 314 MiB. It covers the downloadable example, actual public receiving,
  all three independent certificate families, reporting and comparative checks.
  The seven expected failures are the pre-existing, narrowly scoped missing
  #151 physical views; no new example guard is skipped. All **161** protected
  historical scientific files retain their bytes. An earlier stale generated
  issue-index failure was corrected by regeneration before this clean run.

The four documentation-specific tests also execute the Python blocks from the
worked, public-result, probe-reuse and numerical-policy chapters in order with
download-style inputs. They verify the actual reader workflow, in addition to
the independent formula and damaged-input guards.

Primary reference metadata/content was checked against PubMed for Lee/Richards,
the author's alpha-shape paper, ISTA's CAST publication record, the original
MOLE article in PMC and official SciPy documentation. The ACM publisher endpoint
was inaccessible; the author's copy supplied alpha-shape metadata. Existing
unrelated bibliography content was preserved. No literature-priority or
comparative-superiority claim follows from this selected reference list.

## Execution and retained artifacts

Numerical/example and documentation operations were sequential, one CPU and
one numerical thread, with 6 GiB address-space and 60–120 s CPU limits.
Preflight found about 56 GiB available of 60.5 GiB physical RAM, zero memory PSI
and no active swap traffic in the sampled live interval. Slurm's socket remained
unavailable under this session's permissions; no allocation was claimed.
Observed peak RSS stayed below 320 MiB. Available resources were not treated as
reserved.

Local HTML, previews and raw logs remain in `.cache/dfnd-documentation/` for
maintainer review and the separate #18/#16 publication/qualification routes.
Committed source figures regenerate with `devtools/docs/dfnd_figures.py` using
the existing Matplotlib development dependency. Ordinary Sphinx builds keep
notebook execution off and never submit the studies to original providers.

## Maintenance boundary

Root `AGENTS.md` routes method/policy/catalog/unit changes to the corresponding
chapters, derivations and executable example in the same delivery. Follow the
comparative-finding lifecycle when a correction affects a current limitation;
an old example remains dated history rather than an independently maintained
current-limit list. This book is a curated scientific explanation; accepted
developer contracts retain their authority, and adopting a new algorithm still
requires its own scientific decision/evidence.

## Checkpoint storage review — 2026-11-15

The [storage repair](reference_validator_storage.md) changes neither DFND's
operators, units, morphology nor reference arithmetic. The BenchLab report notes
the operational boundary without claiming new scientific admission. Method
chapters/derivations remain applicable; the executable worked-example regression
is included in the selected receiving checks. Local strict rendering remains
separate from hosted publication and installed qualification.

## Expanded analytic verification review — 2026-11-16 UTC

The [complete original saved-proof panel](../evidence/reference_validator_analytic_panel_v1/README.md)
checks all nineteen numerical profiles and 25 controls in serial/two-worker
modes, with fresh producer-free reading. The validation chapter/report separate
that scope from source construction, paused recovery, larger-case repeatability
and public/installed qualification. DFND operators, units, interpretation and
derivations are unchanged; the worked-example regression remains applicable.
Local strict rendering is separate from hosted publication.

## Four-worker pilot review — 2026-11-16 UTC

The [bounded analytic assessment](../evidence/reference_validator_four_worker_v1/README.md)
adds actual repeated serial/two/four-worker observations and lower-priority
resource receiving. The validation chapter/report distinguish optional measured
benefit on two larger profiles from tiny-case overhead, general scaling and
full construction/resume/public admission. DFND operators, physical units,
derivations and interpretation are unchanged; the worked-example regression
remains in the selected tests. Rendering is checked locally, separately from
hosted publication.
