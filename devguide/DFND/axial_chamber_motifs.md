# Delimit chamber motifs from a certified axial throat

**21 December 2026 · [#178](https://git.uibcdf.org/MolI/topomt/issues/178),
[#179](https://git.uibcdf.org/MolI/topomt/issues/179),
[#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
[#38](https://git.uibcdf.org/MolI/topomt/issues/38).**

Use [`get_feature_axial_capacity(feature_id, include_chambers=True)`](../../docs/content/user/reading_topography.md#measure-the-two-chambers-at-the-captured-probe)
to read two connected chambers at the captured probe. It reuses
the [certified throat](public_axial_capacity.md) and the
[strict section partition](physical_section_partition.md).
The chamber result has its own status. The axial certificate and
its adjacent-radius probes are available independently.

## Qualify the chamber supports

For a resolved parent with one axial throat, cut through the
certified point perpendicular to the opening chord. At the
captured probe, require a single free portal and exactly two
connected parts, one on each side. Removing that portal must
separate the parts inside the hull. Its area is the free area for
probe centers from the exact planar power-cell integral.

Assign each part one certified core and the physical opening at
its end of the axis. The core witness fits in the captured parent
and lies strictly on the identified side, which has one connected
part. Use the original opening map to recover the actual
registered mouth. Both parts retain their clipped contributions
from the original wet regions. Recombining them recovers the
parent's wet-region volume, including when an original region
contributes to both. The two parts have disjoint interiors.

The results are chamber motifs of the registered channel for a
particular capture, probe and section. Each carries a local
`part_id`, a `core_id` from the same evaluation, its positive
volume and its own opening incidence. The common section
connects both parts in the original capture and has an interior
portal with its own identity in the evaluation. The two registered
mouths retain their ownership by the channel.

## Independent control on two meshes

The [two-chamber BenchLab unit](../../docs/content/benchlab/synthetic/two_chamber_tube/core_fields.md)
uses the unmodified twelve-site model and the model with four
additional contained atoms. Both use a received probe of 0.215 nm.
The [tests](../../tests/test_feature_axial_chambers.py) construct
separate verifier models by clipping the exact center hull at
`x = 0`. Each clipped reference has one connected component
and distinct terminal and section boundary patches. The tests
check their volume intervals and verify the section area through
an independent planar calculation. They also compare all
per-region fractions against the separately measured parent.
Reversing the complete source order changes the local opening IDs.
The chamber sides and volumes agree, and the new query follows
renamed parent and mouth IDs. The earlier returned evaluation
retains the names it recorded at calculation time.

| Observation | Original mesh | Mesh with buried atoms |
| --- | ---: | ---: |
| Chamber volumes (Å³) | 7.923815790 each | 7.923815790 each |
| Interior portal area (Å²) | 0.003209507 | 0.003209507 |
| Original mouths incident to each room | 1 | 1 |
| Native wet regions contributing to each room | 6 | 7 |
| Native wet regions divided by the section | 0 | 1 |
| Contribution of the divided region to each room (Å³) | 0 | 0.004265520 |

Both strict clipping backends reproduce the complete chamber
readback on the same SciPy/Qhull capture. The report leaves the
original graph and feature inventory intact. The parent throat
limits agree on both inputs as documented in the axial certificate.

### Cost

Measured on Ixtlilton in `MolI_dev@3.14` on one idle-priority
CPU with one numeric thread. Values are medians of three queries
per backend on an existing capture. Registration took 1.0–1.4 ms.
The isolated strict companion has SHA-256
`9b250c00b309b999c4c84cae6e409c9fcfd4875c00614ff8859fcc54676f1069`.

| Input | Mesh and graph Python / Rust (ms) | Axial query Python / Rust (ms) | With chambers Python / Rust (ms) |
| --- | ---: | ---: | ---: |
| Original | 101.9 / 49.2 | 124.5 / 93.8 | 632.7 / 628.0 |
| Buried atoms | 116.9 / 76.1 | 272.9 / 164.4 | 1130.3 / 1013.3 |

The process peaked at 175,864 KiB including capture and both
backends. The chamber option includes the verified throat,
clipped connectivity and the area and volume calculations.

### Verification

The 50 focused tests passed, including native reprobes, the
independent chamber checks, source reordering, renamed mouths,
single and joint sections and the reader example. Ruff, targeted
mypy and the two development indexes passed.

The wheel from `3a2f2e2a` passed seven installed chamber and
reader tests on both strict backends. The five changed runtime
modules match their source bytes. Wheel SHA-256
`5baaa3baf26c6c8dfba287b5e07690bb6f7f88e52437d06b764fb0ea5ffa51b2`.
The isolated build used Versioningit 2.3.0 from the existing
auxiliary environment and generated its version module,
which accounts for the `.dirty` suffix.

The strict serial Sphinx build passed on `3a2f2e2a`. Its navigation
check covered 549 HTML pages and 240,302 local links. Notebook
execution was disabled for the HTML build. The chamber example
ran independently in the focused and installed-package tests.

## Relation review

The two independently checked extents support geometric
containment in the channel at this capture. The query records
that association through the parent context and its local chamber
motifs. The scientific proposal for a registered `part_of` relation
would identify the chamber as the child and this channel as the
parent under the same result key, frame, probe and spatial support.
It would require acyclicity, explicit endpoint types and stable
identity through filtering, renaming and saving.

The decisive evidence is the connected clipped extent and its
portal and mouth incidence. A native region can contribute to
both chamber motifs. The same atom or region IDs can therefore
appear on both sides. For separate registration, choose a
canonical relation and identity policy under the
[public relation contract](../topography_conceptual_contract.md#6-relations-and-spatial-interfaces).
[#37](https://git.uibcdf.org/MolI/topomt/issues/37) owns the
context and recoverable support of the endpoints.
[#38](https://git.uibcdf.org/MolI/topomt/issues/38) owns typed
relations and the canonical `part_of` graph. Preserve the current
boundary and point connector roles. Use the chamber case as a
consumer of both contracts. The first transfer to a nonaxial
channel needs a qualified separator and independent extent checks.

**22 December continuation.** The [registration study](registered_axial_chambers.md)
uses these two extents as its positive control for the opt-in `Chamber` entries.
