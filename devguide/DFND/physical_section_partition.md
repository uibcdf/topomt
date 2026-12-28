# Physical sections of a strict DFND feature

**21 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[#37](https://git.uibcdf.org/MolI/topomt/issues/37) ·
[#41](https://git.uibcdf.org/MolI/topomt/issues/41).**
See the [registered protocol](../../docs/content/benchlab/synthetic/curved_tube_120/section_partition_protocol.md)
and [case reports](../../docs/content/benchlab/synthetic/curved_tube_120/section_partition.md).

## Select and check a candidate

The earlier bend study supplied a checked route and two transverse
area profiles. Its area and clearance candidates have different
positions. The three selected planes all separate the original
channel mouths. On the Y, rank the finite frontier of the first
valid graph band by shortest remaining hops to each mouth. Use the
corresponding original passage witness and its triangle plane.
The three resulting physical cuts isolate three different mouths.
These results admit several separators within a single passage.

`get_feature_section_partition` accepts a point and normal in the
captured frame. Construct the full finite hull from the checked
tetrahedral faces and clip the all-atom power cells by the two
halfspaces. Exact edge tests give the free connected components on
each side. A strictly free path on a closed, full-dimensional
clipped convex support has a positive clearance margin. A sufficiently
small contraction toward an interior point keeps that path free
and moves it into the same open halfspace. This lets the closed-cell
calculation identify the side pieces of the physical cut.

Decompose the complete plane into connected free patches. Connect
the negative and positive parts incident on each patch. Restore
every connection except the one containing the selected station.
The part graph recovers the original parent when the selected
connection is restored. Original hull openings may be incident
on more than one part. A new cut face enters the connection table
as a planar patch. A verified bypass runs through other patches
inside the finite hull.

`include_portal_area=True` uses the same free-patch witness to index
the planar integral on the complete section polygon. Attach
`area_interval` and `area_status` only to the selected portal, even
for a bypass. A free interior station implies positive area. Require
a positive lower bound and width at most 1e-12 nm² after outward
rounding for `bounded`. Otherwise retain both endpoints with
`unresolved`. An unavailable section has no such portal. The area and
volume switches operate independently. The axial Chamber reader keeps
its original portal schema.

## Measure the clipped supports

The optional volume calculation clips the original per-tetrahedron
power cells. Each free vertex retains its original strict wet region
and its connected clipped part. Integrate their flux contributions
using outward bounds. Per-region sums overlap the original region
integral. Return the per-region fractions and total interval for
every part. The geometry separates plane-part ownership from the
original mesh identities.

The paired junctions retain a physical connector and separate two
mouths on each side. The one crossing has north and south openings
in both halfspaces. The four-window chamber's registered central
box gives 16.555093 Å³ at 0.9375 Å and 4.585216 Å³ at 1.328125 Å.
At the latter radius every original window station is obstructed.
The 20-site tube transfers the same cut close to closure and
reproduces the independent left and right bounds. The clipped
parts are evaluations on a parent. Nested feature registration
requires the spatial relation and family checks under #37 and #38.

The [axial chamber delivery](axial_chamber_motifs.md) uses that
partition at a certified single throat and returns both
connected rooms as parent motifs. Each keeps the original mouth
and core witness. The selected portal keeps its free area.

## Verify against a separate construction

The reference starts from verified full-hull power cells. For each
halfspace, it intersects the original edges with the plane and
adds the independently reconstructed cap components. It compares
all side pieces, matched physical openings, portal endpoints and
the groups left after omitting the selected portal. Use the
pre-existing certified bend and Y meshes as reference inputs.
The small controls rebuild their reference proofs on demand.

The rejoining arm retains two crossings through the plane. Closing
its left gate stops the bypass. The new variant with one enlarged
wall atom preserves the independently verified return. The tube at
its upper probe returns an unavailable station. Runs use the Python
and Rust strict capture backends on the same SciPy/Qhull inputs.
The section query uses the same exact geometric calculation for
both captures and leaves wet and dry data intact.

| Replay | SHA-256 |
| --- | --- |
| [Bend](../../docs/content/benchlab/synthetic/curved_tube_120/section_partition_v1.json.gz) | `c2d5eade0394b3b5664ac95b03d64b552bc37afd3ff3438ad365e2534c574ce0` |
| [Y](../../docs/content/benchlab/synthetic/branched_tube_y/section_partition_v1.json.gz) | `b558106f4de3b3e2fa38d0cdf30e9d5d5f5fd3c84581f8f818f10fc3a749d512` |
| [Lattices](../../docs/content/benchlab/synthetic/paired_channel_junctions/section_partition_v1.json.gz) | `42ac8b6af2dda9bfb0d1a3642a10c932e4f05c574ffc2bc20b088b24d2366a12` |
| [Side arms](../../docs/content/benchlab/synthetic/channel_with_rejoining_side_arm/section_partition_v1.json.gz) | `c659250f0247f95c26732ade0d33d0b90341e12efa29bef5f59c62034a703b62` |
| [Four-window chamber](../../docs/content/benchlab/synthetic/chamber_with_four_windows/section_partition_v1.json.gz) | `b540864a56a9760576f7963d4d1789bcd29a76e5a19f39202cb2b4af40d0e626` |
| [Threshold tube](../../docs/content/benchlab/synthetic/two_chamber_tube/section_partition_threshold_v1.json.gz) | `c86188a7189eaf774dc6f83c44578b993f3dfa221520b130e9737cbd9a899917` |

The Rust companion built in disposable scratch has SHA-256
`277930f7bfd12d4255ca863c30c0a73b752702615ed99e9d45ec64631c075c83`.
On Ixtlilton under `MolI_dev@3.14`, each bend cut took 2.2–3.7 s
of native evaluation and each Y cut took 1.1–1.8 s. The series
including independent verification peaked at about 318,000 KiB.
The paired-lattice capture took 0.20–0.30 s plus about 0.005 s for
registration. Its middle cut with clipped volumes took 1.0–1.2 s.
The side-arm captures took 0.3–0.5 s, with 1.1–2.3 s per section and
its volume integrals. One run used a single idle-priority CPU
and one native worker. Optional section work starts upon request.

Replay from source with a fresh output path and one worker.
The bend and Y take the certificates documented in
[bend sections](bend_sections.md#reproduction) and
[the Y checkpoint](notebook_laboratory_checkpoint.md).
Use `--certificate` with those runs.

```bash
python -m devtools.benchlab.section_partition_study side_arms side-arms.json.gz --backend python
python -m devtools.benchlab.section_partition_study lattices lattices.json.gz --backend rust
python -m devtools.benchlab.section_partition_study chamber chamber.json.gz
python -m devtools.benchlab.section_partition_study threshold threshold.json.gz
```

This qualification covers a single plane and blocking a single
connected planar patch. The [joint partition study](joint_physical_partition.md)
extends the calculation to several selected patches and measures the
resulting spatial supports. The [spatial itinerary](spatial_characterization_itinerary.md#5-locate-and-review-motifs)
tracks transfer across families, boundary ambiguity and promotion.
