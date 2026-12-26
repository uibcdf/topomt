# Certified chambers in the Topography registry

This delivery covers the axial containment slice of
[TopoMT #38](https://git.uibcdf.org/MolI/topomt/issues/38) and uses the
[captured spatial references](../topography_spatial_support.md) from
[#37](https://git.uibcdf.org/MolI/topomt/issues/37).

## Admission and lifecycle

`get_feature_axial_capacity(..., include_chambers=True)` remains the reader for
the two measured motifs. `register_axial_chambers(feature_id)` explicitly admits
both as `Chamber` features when the channel supplies one certified throat, two
connected clipped supports and one distinct original Mouth on each side.
The registration reads the evidence from the current capture and accepts no
caller-supplied support references. Positive chamber volume and portal area
are part of the certificate. The original atom inventory, wet and dry graphs,
and native feature classification are independent of this operation.

`PartOf` is an immutable record from the registered chamber to its captured
channel. It keeps the child, parent and opening supports, the physical mouth and
portal incidence, the cut and a core witness. Its volume and area intervals use
explicit nm³ and nm². The original Mouth is provenance of exterior incidence.
`get_part_of_relations` finds the record from the chamber, channel or original
Mouth. The legacy point and boundary links remain available from `parents_of`
and `children_of`.

The registry owns one record per chamber. A Channel may contain several
Chambers. The endpoint roles make this path acyclic. Registration is
idempotent for an already registered clipped extent. A detached Chamber
needs readmission through its parent's certificate. Source occurrences and
probe queries are checked before registering. Rename updates the address of
every affected endpoint while previously returned records remain historical.
Copies and pickle preserve the records. Removal of a Chamber discards its
edge. Removal or replacement of a channel or original Mouth with dependent
chambers is rejected until those dependants have been removed.

## Atom roles on both sides of the throat

**26 December 2026 · [#37](https://git.uibcdf.org/MolI/topomt/issues/37),
[#38](https://git.uibcdf.org/MolI/topomt/issues/38) and
[#180](https://git.uibcdf.org/MolI/topomt/issues/180).** A registered
chamber can be passed to `get_feature_wall_areas` or
`get_feature_atom_contacts` at its original probe. The returned
`part_of` relation identifies the child, channel, cut and incident Mouth.
The channel keeps its component key and original local region IDs.
An unregistered alternative remains an evaluation on its parent.

Check the occurrence, mesh, probe, result key and registered supports before
using the half-space. Recompute its reduced key in nm and convert the offset
to lattice units. Intersect each solid power cell of a wet carrier with that
closed half-space, dropping intersections of zero volume. A strictly free
corner implies nearby free interior points. Conversely convex power attains
its maximum at a vertex, so a cell without a free corner supplies no free
volume. Label each free corner by the original wet region and select the
channel's labels. Registration already certified one connected part on
that side. A new cut or an unregistered chamber would need its own check.

For the interior witness, let $q>0$ be the corner power and $s$ its
directional derivative towards the clipped cell's vertex mean. A fraction
$q/(2(q+|s|))$ of this segment stays strictly inside the cell and has
power at least $q/2$ by convexity. This also works when a free vertex
lies on the cut. The [wall integral](feature_wall_areas.md) and
[limiting contacts](feature_atom_contacts.md) use the clipped facets,
including the plane in the flux calculation. Only the exposed spherical
patches count toward wall area. A row aggregates contributions from
the same original region on that side. It makes no new connectivity
claim about the intersection of that individual region with the cut.

Use *atoms lining this chamber* for `wall_atom_indices` in this study.
Every such atom has a positive-area patch. Point and curve contacts
belong in `contactable_atom_indices` even with zero area. An atom
supporting a carrier may be strictly buried. Leave `Chamber.atom_indices`
unset and keep the original channel inventory. No change to other
providers' lining definitions follows.

The [six-chamber replay](../../docs/content/benchlab/synthetic/two_chamber_tube/chamber_atom_roles.md)
checks both sides on the original mesh, after adding four buried atoms
and after moving only the central ring. The independent domains come
from the ring coordinates. The checker reconstructs one connected
region in each box, tests limiting contacts and sums oriented triangle
fluxes per site. It uses the same exclusion model with a separate
partition and integral. Check overlap within $10^{-12}$ nm² width
for the center and atom areas. Symmetry gives an additional check on
the original geometry. The terminal expanded spheres stop short of
the middle plane and each middle atom contributes half on either side.
The shifted control breaks that symmetry.

## Static acceptance panel

| Control | Accepted interpretation |
| --- | --- |
| [Both matched-ring meshes](axial_chamber_motifs.md) | Two admitted chambers, each with 7.92382 Å³ and one terminal opening at 2.15 Å. The free interior portal is 0.00320951 Å². The buried-atom mesh has a native region contributing volume to both disjoint halves. |
| [Curved tube](physical_section_partition.md#verify-against-a-separate-construction) | Three independently verified separating planes with clipped connectivity and original mouth assignment. Alternative plane locations remain visible. |
| [Four-window chamber and returning arm](joint_physical_partition.md) | The supplied windows define a 16.55509 Å³ central volume at 0.9375 Å, verified independently. In the return control, blocking one of two portals leaves a single surviving connected piece incident on both original mouths. |

The nonaxial controls qualify section measurements and their physical
incidence. The bend permits alternative valid planes, and the four-window
chamber uses several supplied cuts. Extending automatic chamber admission
requires a criterion for choosing the chamber boundaries and checking their
extent on a held-out geometry. The [chamber reader](../../docs/content/user/reading_topography.md#how-much-of-a-chamber-is-shared-by-several-cuts)
reports the bounded extent and preserves distinct alternatives on the original
Channel.

## Catalogue review

**Pocket and open depression.** The open shell retains a fitted but enclosed
probe center after its mouth closes. The blind well and groove give a
whole-hull no-trapping certificate over the tested radius range starting at
1.4 Å, even where the well separates into two open pieces. Strict DFND reports
`Pocket` for these one-opening depressions at the small capture. Retain that
compatibility family and report enclosure over a certified probe interval as
a separate observation. A point with no trapped radius gives a result about
that point. A conclusion about a whole depression requires covering its
habitable space. Aspect ratio and total area ratios alone do not qualify a
generic morphological refinement. [Fixed-position and whole-hull study](feature_depth_and_sections.md#continue-beyond-channels)

**Percolation and confinement.** Preserve finite passage between named
boundary portions and local confinement along a path as separate questions.
Both lattices have locally enclosed entrances. At 0.4 Å, the independently
proved direct-escape subsets already cover 73.31–73.32% and 73.76–73.77% of
their respective free volume. Direct escape can coexist with a local barrier.
Retain both descriptors and their scale and support. A whole-feature label
from mouth count, total wall area or a single confined entrance would discard
that distinction. [Lattice evidence and qualifications](lattice_exposure.md#consequence-for-the-catalogue-review)

## Verification

On Ixtlilton in `MolI_dev@3.14`, 47 focused tests passed in 35.93 s,
including exact wet/dry and public-inventory comparison across Python and
Rust on the two axial meshes. The additional catalogue, independent-section,
and executable-reader selection passed 79 tests in 113.60 s. One worker
ran each execution. Peak RSS was 356,536 KiB and 355,944 KiB respectively.

Both strict backends replayed the three curved cuts and the four-window joint
partition byte for byte against the frozen records. Single-backend wall
times were 31–34 s and 19–21 s respectively, including independent reference
checks. A bounded replay of the returning arm shared its checked reference
between the two backends and matched the frozen result in 32.84 s. The broader
four-variant side-arm replay reached its time limit after checking the blind
and returning controls. The targeted replays do not certify that full replay.
SciPy/Qhull supplied the subdivision. The isolated clipping wheel was
`topomt_dfnd_rust-0.1.0-cp311-abi3-linux_x86_64.whl`, SHA-256
`3d9b8d4a7f41ab59673c4180481ab5a2b144eda5cb625c3590bfe91fbf36ecf2`.

The wheel built from `af480198` passed the ten installed chamber and reader
tests with both strict backends available. The five changed runtime modules
matched the source bytes. Wheel SHA-256
`9706212e809fdf934586ea5b92fa9c752caa42b949fbce8f0d6f9b7cc2a6c906`.
Versioningit 2.3.0 generated the version module in the isolated checkout,
which accounts for the `.dirty` suffix. Ruff, focused mypy and the two
developer indexes passed.

The strict Sphinx build from `af480198` verified 549 pages and 240,310 local
links with notebook execution off. The registration example ran from source
and from the installed package.

The full stage still requires family-level review and qualification. The
implementation here establishes public containment for two axial chambers;
the verified nonaxial sections retain their supplied geometry and scope.

**Nonaxial continuation.** The
[tested alternatives](../../docs/content/benchlab/synthetic/chamber_with_four_windows/nonaxial_admission.md)
preserve a common chamber and a measurable interval of disputed volume despite
identical ownership and incidence. The bounded study retains each alternative
and requires additional spatial evidence before admitting a unique child.

**Pose evaluation.** A saved axial cut also defines the half-space for
[chamber occupancy](resident_pose_evaluation.md#what-the-tube-measures).
Check both the chamber relation and the parent before measuring. The
empty-volume integral uses original atomic radii. Retain the existing
probe-center volume and its certificate as a separate measurement.
