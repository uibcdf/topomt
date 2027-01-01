# Stage 6 wet feature coverage

Use the [family acceptance criteria](wet_feature_delivery.md#acceptance-by-family)
and the [original progress counter](notebook_laboratory_checkpoint.md).
Each row describes a bounded control. Detection, measurement, public
registration and interpretation are separate checks. Counts of openings,
candidate cuts and backends give evidence within a control.
The [stage 6 closeout](stage_6_closeout.md) records acceptance on this panel
and the follow-up scope.

| Family or field | Evidence and public readback | Remaining scope |
| --- | --- | --- |
| `Void` and absent wet space | The tetrahedron at 1.4 Å has a positive enclosed center volume and a computed zero opening area. At 1.7 Å there is no wet feature to measure. The closed shell check recovers original source support and enclosed depth convention. The toroidal case preserves a route around a locally blocked chord. [Volume](../../tests/test_feature_center_volume.py) · [Openings](../../tests/test_feature_opening_areas.py) · [Circuit](../../tests/test_toroidal_threshold.py) | Match and quantify localization of multiple enclosed volumes when cavities merge or vanish on a new independent profile. |
| One physical opening | The opened shell traps an admissible larger probe. The blind well and groove retain open escape over their independently covered interval. `Pocket` is the reported strict family. At 1.4 Å the separated gates have two pockets on the same six support atoms, with different wall atoms and verified separate openings. The [matched wells](../../docs/content/benchlab/synthetic/matched_well_collar/index.md) show that the fit and escape response can change between two positions in one initial `Pocket`. [Access](../../tests/test_single_opening.py) · [Contacts](../../tests/test_feature_atom_contacts.py) | A portable refinement distinguishing `Pocket`, `OpenConcavity`, `Groove` and `Cleft` needs support-level evidence of trapping or continued escape as well as a held-out geometric classification. |
| `Channel` and local passages | The curved tube has verified alternative separators. The crossing, separate forks and returning side arm retain their original openings and explicit bypass evidence. The matched-ring tube provides a public parent and two independently supported chamber relations. Three nonaxial controls retain the same arm incidence at three physically distinct cuts. The [public chamber evaluation](../../docs/content/user/reading_topography.md#how-much-of-a-chamber-is-shared-by-several-cuts) exposes all three extents. [Single cut](physical_section_partition.md) · [Joint cut](joint_physical_partition.md) · [Registered chambers](registered_axial_chambers.md) · [Nonaxial alternatives](../../docs/content/benchlab/synthetic/chamber_with_four_windows/nonaxial_admission.md) | A nonaxial admission rule needs evidence distinguishing the candidate extents. Two-scale narrowing failed at the reference windows. |
| `Percolating` and confinement | The regular and displaced lattices distinguish finite passage, confined entrances and extensively exposed interior. Both return the physical openings even when the registered parents have different labels and mouth counts. Dry geometry provides separate support evidence. [Lattices](lattice_exposure.md) · [Dry banks](dry_banks.md) | Route-scale exposure can remain unavailable beyond the verified intervals. The controls supply no general whole-feature threshold. |
| `Mouth` and internal apertures | Read the connected hull patches and area on the tetrahedron and separated gates, including closed and two-owner profiles. The matched-ring `part_of` record distinguishes the external Mouth from the interior portal. [Area guards](../../tests/test_feature_opening_areas.py) · [Registered evidence](registered_axial_chambers.md) | A general internal window needs a reproducible owner and boundary, including competing placements on neighboring necks. |
| Multiple motifs on one parent | The matched-ring case sustains two chamber identities with one portal. Branched and returning structures retain separately measured junctions, arms and alternatives. Competing nonaxial extents coexist on their parent without a unique admission. [Motifs and supports](public_channel_motifs.md) · [Chamber admission](registered_axial_chambers.md) | A qualified funnel and general nested-feature admission retain their own reference requirements. |

The [six layer and packing controls](layer_controls_2026_12_31.md)
verify simultaneous ownership across multiple parents. Enlarging
the probe leaves one pocket and one void within the earlier support
of a single channel. A separate one-node void loses all fit between
1.4 and 1.402 Å. The exact point and opening checks establish
connectivity. Quantitative volume and nested feature extent need
their own measurements.

The [five shell controls](shell_controls_2026_12_31.md) trace
`Channel` through `Pocket` and `Void` to complete loss of fit. The
100 aperture observations include two verified splits between cuts.
The 77-mouth result on one porous chamber is a control against
interpreting mouth count as branch count. All five catalogue results
require wall atoms beyond the wet tetrahedron support.

The [four depressions](depression_controls_2026_12_31.md) extend the
one-opening controls. All four escape at and above the initial probe
where they still fit. Their transverse profiles, dry connectivity and
wall atoms differ. A lower well accessible at 0.8 Å admits two
separators with the same mouth incidence but different volumes.
The [fold continuation](fold_section_protocol.md#continuous-transverse-widths)
verifies continuous narrowing locally. The remaining whole-shape
and nested admission criteria still apply.

The public behaviour is documented on the [reader's feature map](../../docs/content/user/feature_hierarchy_doc.md).
For wider coverage, add independently measured profiles where the right-hand
column identifies a concrete missing test. Retain the corresponding open
work under [TopoMT #38](https://git.uibcdf.org/MolI/topomt/issues/38),
[#179](https://git.uibcdf.org/MolI/topomt/issues/179) and
[#180](https://git.uibcdf.org/MolI/topomt/issues/180).

## Executed review, 22 December 2026

The family review passed 107 tests in 130.36 s on `MolI_dev@3.14`, with
peak RSS 396,540 KiB. The three new archive checks and the box-isolation
check passed in a separate panel that also repeats the two logic guards.
The combined selections have 111 distinct passing tests. The panels cover input/support
and atom-contact ownership, strict opening areas and center volumes, the
open shell and depressions, lateral exits, both lattices, the toroidal
transition and registered `part_of`. Ruff, focused mypy and the offline
indexes passed.

The three nonaxial replays compared strict Python and Rust on the same
SciPy/Qhull inputs and independently checked all nine trial cuts. Each
replay used one idle-priority CPU, one numerical thread and at most
191,084 KiB peak RSS. The near elbow, stepped outlet and local wall control
took 52.54, 52.32 and 59.59 s respectively. The isolated Rust clipping
wheel has SHA-256
`f8c4c58b28a57de6afcdc920c8adaf82042ae29a122b2f9c602a01bd5eb80597`.
The [admission study archives](../../docs/content/benchlab/synthetic/chamber_with_four_windows/nonaxial_admission.md#reproduce-the-comparison)
retain the model identities and checked bounds.

An exact distance-to-box check explains the equality of the elbow and
stepped volumes. Each changed atom in the distal edit is at least 3.125 Å
from the largest candidate box, farther than its expanded radius. The local
wall edit reaches the box and independently changes the measured extent.

The follow-up of the [returning-arm replay](registered_axial_chambers.md#verification)
matched the frozen blind, blocked-return and enlarged-wall variants on both
strict backends. The first two variants separate and the enlarged-wall case
retains a verified bypass. Sharing each checked reference between backends
took 86.20 s in total, with peak RSS 200,828 KiB. These runs and the previously
verified return case complete the four-variant replay.

The strict Sphinx build of `aaedff7c` verified 552 HTML pages and 243,210
local links. Notebook execution was disabled. The new BenchLab section links
all three frozen receipts and both protocols.
