# Joint physical sections of a strict DFND feature

21 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[#37](https://git.uibcdf.org/MolI/topomt/issues/37) ·
[#38](https://git.uibcdf.org/MolI/topomt/issues/38).

## What the query establishes

1. Freeze the candidate geometry. On the Y, select the closest
   original frontier patch by hops to the relevant mouth for
   each arm of the first valid graph band. Preserve ties as
   alternative sets. The four windows and paired connector use
   known physical planes to qualify the measurement.
2. Subdivide the finite hull by the planes. Build the exact positive-power
   skeleton in every full-dimensional sector. Identify each cap fragment
   in the complete planar decomposition for its source plane. Mark
   every fragment of a selected original patch as blocked. The
   surviving connections define the reported pieces. Restoring all
   caps recovers the original parent.
3. Record the original physical openings of each piece. An existing
   opening can occur in several pieces. When requested, clip the
   per-tetrahedron power cells, integrate original region fractions and
   check enclosure overlap with the original volume for every region.
   Pieces can share regions, so retain the fractional intervals.
4. Return the analysis from the captured parent with its
   result, mesh and component identities. The partition key depends on
   the original selected free patches and canonical planes. Reversing
   normals, reordering stations or supplying several stations in one
   patch retains this key. A request with any unavailable station
   returns its input indices and an empty partition.
5. Compare against the independent reference and the held-out return
   geometry before considering these boundaries for feature registration.

`parts` represent connected subsets within individual sign sectors.
`remaining_components` can join several parts through unblocked
portals. `boundary_portal_ids` lists blocked fragments that separate
one remaining component from another. A selected patch can still be
bypassed. Portal and part IDs are local to the partition. The
[reader](../../docs/content/user/reading_topography.md#what-space-do-several-sections-delimit-together)
uses `Topography.get_feature_joint_partition` with the strict
`shared_faces` result.

## Independent verification and observed cost

The [registered protocol](../../docs/content/benchlab/synthetic/chamber_with_four_windows/joint_partition_protocol.md)
specifies the inputs before verification. The verifier starts from
checked full-hull power cells and clips their certified extreme
vertices and edges using exact rational intersections. It independently
rediscovers edge incidence from active plane pairs. It applies
all-atom segment clearance, compares the complete clipped parts in the
parent, and matches each interface fragment, its endpoints, its
blocking and the surviving groups. It also rematches original mouth
incidence along hull facets. Strict free space permits a small path
perturbation away from intersections of planes, which makes gluing at
positive-area interfaces sufficient.

The chamber and paired connector also agree with the independently
integrated fixed boxes, both in total and for every original region.
The Y's volume is specific to the chosen three planes and has
independent topology support. The rejoining fixture and the reserved
wall change retain two continuous original routes verified against all
atoms. The two patches individually permit bypass and together isolate
the two original mouths. The [BenchLab report](../../docs/content/benchlab/synthetic/chamber_with_four_windows/joint_partition.md)
records the resulting geometry and incorporates the reserved case into
the rejoining side-arm unit.

On Ixtlilton in `MolI_dev@3.14`, the Y joint topology took about
2.7–3.1 s and with requested volumes 47–52 s. The connector and
four-window chamber each took about 0.2–0.4 s for topology and
1.0–1.5 s with volume. The separate independent replays took 7–8 s for
the Y with its existing certificate and about 13 s apiece for the
small fixed-box cases with regenerated certificates. Peak process RSS
including the reference reached about 310,000 KiB. Results agreed
between strict Python and Rust captures using one worker each.
These timings measure the whole optional query. Its exact spatial
reader is shared by both backends. The Rust clipping companion build
hash was `277930f7bfd12d4255ca863c30c0a73b752702615ed99e9d45ec64631c075c83`.

## Reproduction and acceptance

Run from source with a fresh scratch output path, one worker per
replay and the independently checked Y certificate. Each replay
uses SciPy/Qhull triangulation. Compare output archives byte for byte
across the strict Python and Rust capture backends.

```bash
D=/fast_data_2/MolI/topomt/local_data/benchlab
Y="$D/catalog-topology-2026-12-05/branched_tube_y/2_4/certificate.json"
python -m devtools.benchlab.joint_partition_study y y.json.gz --certificate "$Y"
python -m devtools.benchlab.joint_partition_study connector connector.json.gz
python -m devtools.benchlab.joint_partition_study chamber chamber.json.gz
python -m devtools.benchlab.joint_partition_study rejoin rejoin.json.gz
```

The Y certificate's checked record digest is
`afb0dccf53514471a997fb42510c778434dbc90b67479284a21556b0e41a47f0`.
Use `--backend rust` with a separately qualified local clipping
companion. The topology-only route is the default in the public API.
Measurement width for these controls is at most `1e-9 nm³`.

| Replay | SHA-256 |
| --- | --- |
| [Y](../../docs/content/benchlab/synthetic/branched_tube_y/joint_partition_v1.json.gz) | `82948801482aa1d09c13e4ced63bb6392a1f0fa6e860daa16b0da060d5b457f9` |
| [Paired connector](../../docs/content/benchlab/synthetic/paired_channel_junctions/joint_partition_v1.json.gz) | `05afb30fd1e8de582fd71c798dce1400899818ff78a54df4d32540e673281597` |
| [Four-window chamber](../../docs/content/benchlab/synthetic/chamber_with_four_windows/joint_partition_v1.json.gz) | `826d252e9004233965af9c732b4b1ed5dd41f68f79674c9f885de18e26c6d107` |
| [Rejoining and reserved arm](../../docs/content/benchlab/synthetic/channel_with_rejoining_side_arm/joint_partition_v1.json.gz) | `44d978a3bab677c59ebf7f111493587ce6c46bd9066e0758f30ce6fa4a698754` |

The candidate gate now accepts several simultaneous planar boundaries.
The [boundary-alternative study](boundary_alternatives.md) overlays and
compares distinct choices, preserving their separate mouth groups.
The central piece of a virtual cut by itself shows that the selected
patches enclose that space. A chamber promoted to the public catalogue
would also need independent evidence for its role and extent under
the original conditions, stable site and boundary attribution across
relevant alternatives, and a validated typed containment relation.
Use the resulting controls on the Y, broad windows, offset openings
and the surface depression to qualify a family rule. Retain ambiguity
where alternatives delimit materially different volume. Stage 5
remains partial. This delivery registers no new child findings.
