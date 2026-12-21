# Hull switches, ownership and an axial throat

This checkpoint covers the three controls under [wet feature delivery](wet_feature_delivery.md)
and the [spatial itinerary](spatial_characterization_itinerary.md).
Track spatial interpretation through [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)
and public support through [#37](https://git.uibcdf.org/MolI/topomt/issues/37)
and [#38](https://git.uibcdf.org/MolI/topomt/issues/38).

## Change the active face of the hull

The [registered box](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/switching_footprint_protocol.md)
has a wall on `x + y + z/2 = -3/32` in nm. A horizontal cut
changes from the positive y-face to the negative x-face at
`z = 5/16 nm`. Both sides of the window are affine within each
height band. Add the rational face switch to the same event
schedule as the moving-edge sphere and pair events. Preserve the
previous fixed-footprint replay as a regression.

The [observations](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/switching_footprint.md)
bind the recovered plane to wall atoms 8, 9 and 10. Treatment of
the corner connects the two basin witnesses at the switch. Both
DFND backends agree with the independent power-cell validator in
five specified thin slabs. This evidence covers the finite
sections of an axis-aligned box.

## Audit ownership on alternative cuts

The [ownership audit](../../docs/content/benchlab/synthetic/two_chamber_tube/motif_extent_audit.md)
records missed and excess center volume, assigned regions, opening
incidence and volume that every alternative leaves unassigned.
Admissible alternatives preserve the prescribed opening incidence.
For the paired forks they also reproduce both junction degrees
and the one connector. Retain the rejected merged alternatives.

In the open 20-site tube, about 0.070524 Å³ is disputed between
rooms. The independent clipped reference divides that amount
equally between the two sides. In the paired forks, about
2.701677 Å³ is disputed between the junctions and connector even
after confirming the four terminal arms. Disagreement on the
extent of one region can coexist with agreement on the number of
openings and the connectivity of the major parts.

## Parent ID measurement

`Topography.get_feature_axial_throat(feature_id)` verifies a
point on each of two physical openings of one captured strict
parent. Candidate endpoints start at the mean of the opening's
carrier vertices. If necessary, try its exact orthogonal
projections on those hull triangles, followed by recorded free
patch witnesses. The point locator checks both opening patch
and component membership. The result records how each endpoint
was found. Testing a chord costs one nearest-position clearance
calculation per atom plus endpoint checks.

Use the lower and upper clearance bounds to certify that the
chord is passable and that its minimum is below both endpoint
clearances. Keep every axial candidate that survives the
enclosure. A resolved position gets an extent at a comparison
radius between the local minimum and the smaller endpoint
clearance. Every probe-expanded atom gives an excluded
interval on that chord. The connected unions of inner and outer
intervals containing the minimum bound the extent.

The two four-ring meshes reproduce the locus and interval for
`throat_first`. The independent all-atom reference checks the chord
and the probe-expanded geometry. Splitting at a larger captured
probe yields two one-opening parents and an unavailable axial
measurement for each. The thin PDB tube verifies the patch
witness fallback and exposes a chord that fails the clearance
check while a graph route between the mouths exists.
See the [public example](../../docs/content/user/reading_topography.md#where-does-a-straight-passage-narrow).

## Reproduction and remaining scope

Run each command with a private output path. The Python and Rust
snapshots compare directly. The tube section of the audit reads
the frozen paired-mesh reference. Replay at the chosen backend
reconstructs the two junction controls and checks the saved
region membership before summing their volumes.

```bash
python -m devtools.benchlab.switching_footprint switch.json.gz --backend python
python -m devtools.benchlab.motif_extent_audit extent.json.gz --backend python
python -m pytest -q tests/test_switching_footprint.py tests/test_motif_extent_audit.py tests/test_feature_axial_throat.py
```

| Frozen evidence | SHA-256 |
| --- | --- |
| Changing-footprint observations | `b1a16f1eaa604053951420c8473be8b7db0b1029934c58a5ea1854999609f6ea` |
| Motif extent audit | `f263391a7c27d388036bfea6d14c0e71518140216419f5bc66009baf8bc6f267` |

The bounded result is a motif on the chosen chord. Future work
includes transferring to bent and multi-opening channels and
delimiting junctions and chambers in three dimensions. Stage 5
remains partial pending the family-wide delivery conditions.

## From the predicted throat to both rooms

The [BenchLab transfer](../../docs/content/benchlab/synthetic/two_chamber_tube/inferred_chambers.md)
uses the parent query to predict the normal plane and integrates the
clipped volume of each wet region. It compares the result with the
[frozen supplied-plane certificates](../../docs/content/benchlab/synthetic/two_chamber_tube/throat_volumes.md).
At the first separated radius the comparison transfers the last
connected plane as a fixed selection. The two connected radii of
each control recover `x = -1/4 nm` on both meshes. Each side keeps its
original hull opening. Intersecting volume bounds from the two
backends, both meshes and the independent reference support the
reported volumes.

The 20-site mesh has two positive room contributions from region 7
at 2.15 Å. At closure, each resulting DFN component coincides with
one clipped side in the control. The records include the carrier
atoms, original hull patch and terminal region IDs, source result
and mesh keys, reference certificate hashes and the dry result
digest for the requested probe. Python and Rust produced byte-identical
archives for all 12 observations. One worker on Ixtlilton under
`MolI_dev@3.14` used 53.0 s and 175,000 KiB peak RSS for Python and
53.2 s and 176,000 KiB for Rust, rounded to the displayed precision.
The study used SciPy/Qhull for both meshes and the isolated Rust
clipping binary SHA-256
`277930f7bfd12d4255ca863c30c0a73b752702615ed99e9d45ec64631c075c83`.

Replay with `python -m devtools.benchlab.inferred_chambers chambers.json.gz --backend python`.
The [artifact](../../docs/content/benchlab/synthetic/two_chamber_tube/inferred_chambers_v1.json.gz)
has SHA-256 `db0f54525d7c21ac9667fbb3de9fa6e5a3ca63478146c323fcdcb1b68d905773`.
The next transfer is a checked curved route with section normals at
more than one tangent scale. Compare the candidate locations and
their incidence before selecting an internal boundary.

## Refined bend, spatial junctions and public queries

The [bend refinement](../../docs/content/benchlab/synthetic/curved_tube_120/throat_refinement.md)
compares two secant scales at eight new planes. The refined area
minima agree at 9.260 Å from the entry. The separate all-atom
clearance minimum is at 13.490 Å. The measured route remains
feasible. An attempt to rebuild the bend certificate exceeded
180 CPU seconds. The completed replay reused the existing
checked certificate identified in [bend sections](bend_sections.md)
and took 86.03 s elapsed with 317,256 KiB peak RSS.

The [physical-part comparison](../../docs/content/benchlab/synthetic/paired_channel_junctions/physical_parts.md)
verifies the volume of every junction, arm and connector voxel,
including parts of wet regions that extend across those roles.
Two nearby junctions and a true four-arm crossing differ in
physical incidence. On the Y, the independently checked caps
retain their one-mouth associations while the unrefined and
thinned graph regions give different extent errors. Whole-region
assignment can miss a positive volume even when the graph
correctly locates the terminal corridors.

The [route reader](../../docs/content/user/reading_topography.md#measure-clearance-along-a-route)
accepts an explicit polyline and returns its clearance and possible
limiting positions. The [junction reader](../../docs/content/user/reading_topography.md#inspect-candidate-junctions)
returns all supported cuts for its three- or four-opening parent.
It separates a split in topology, such as one crossing or two
linked forks, from changes of spatial support within a topology.
The 3D partition in this study uses independently declared
physical boundaries. These volumes qualify the case comparisons.
A general selector for three-dimensional separating surfaces
and registration of delimited pieces retain their own open gates.

## Qualification of the delivered queries

The [reserved panel](../../docs/content/benchlab/synthetic/junction_with_narrow_arm/motif_qualification.md)
checks narrowed, rejoining and near-closure geometries. Python
and Rust reproduce the same wet and dry identities and verified
query decisions. On Ixtlilton in `MolI_dev@3.14`, one CPU and
one worker, the junction query took 0.013 s after 0.48–0.52 s
of detection for the narrowed arm. The two supplied routes of
the rejoining arm took 0.41–0.42 s together after 0.27–0.31 s
of detection. Registration took 0.001–0.011 s per result.
The four-profile run took 4.27 s elapsed per backend and peaked
at roughly 188,000 KiB RSS. These timings include no search for
an optimal route. The physical-part replay took 75–83 s per
backend and peaked at roughly 300,000 KiB RSS.

| Evidence | SHA-256 |
| --- | --- |
| [Refined bend](../../docs/content/benchlab/synthetic/curved_tube_120/throat_refinement_v1.json.gz) | `2f5935bec6d1700c49c975f2ad33c11ee90ed5245025cd4eb4dc58eebc06c618` |
| [Junction parts](../../docs/content/benchlab/synthetic/paired_channel_junctions/physical_parts_v1.json.gz) | `031aaf2f1b15e0fcacc51dead84594e1277122436ff8ac0fd34c3f3874868f63` |
| [Public qualification](../../docs/content/benchlab/synthetic/junction_with_narrow_arm/motif_qualification_v1.json.gz) | `388b21d268822df47a4c3af0c4e947c47856ea9c9c4d569d2eb732b182305282` |

The bend replay accepts the existing certificate via
`python -m devtools.benchlab.curved_throat_study bend.json.gz --certificate "$CERT"`.
Other replays are `python -m devtools.benchlab.junction_physical_parts
junctions.json.gz --backend python` and `python -m devtools.benchlab.motif_qualification
qualification.json.gz --backend python`. Use a fresh output path and repeat
the latter two with `--backend rust` when available.

The panel qualifies the reported scope of these two queries. The
feature and motif plan keeps the broader requirements for spatial
selection, boundary relations, further transfers and coverage by
feature family.

The [single-section delivery](physical_section_partition.md) now
checks whether chosen passages disconnect or have a bypass.
It attaches clipped pieces, original opening incidence and optional
fractional volumes to the registered parent.
