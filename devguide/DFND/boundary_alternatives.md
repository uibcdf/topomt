# Comparing physical boundary alternatives

21 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[#180](https://git.uibcdf.org/MolI/topomt/issues/180) ·
[#37](https://git.uibcdf.org/MolI/topomt/issues/37) ·
[BenchLab results](../../docs/content/benchlab/synthetic/branched_tube_y/boundary_alternatives.md).

## Method and scope

For one captured strict parent, form the joint arrangement of every
available candidate plane. The arrangement's connected parts are disjoint
in volume. Restore each portal outside the original patches selected by
a candidate and recover its connected pieces. Associate each evaluation
landmark with its piece when it is strictly free on the surviving support.
A landmark on a blocked patch raises no claim of surviving membership.
Record rejected stations and original connectivity before applying cuts.

For pieces $A$ and $B$ at the same landmark, add the volumes of
their common parts and of the two exclusive sets. This measures
$A\mathbin{\triangle}B$ from its disjoint parts, including when different
fractions of one original DFN node lie on opposite sides. No subtraction
of rounded total volumes is needed. Equality of support means equality
of the connected part sets in this common arrangement. The bounds
concern the specified cuts and probe. Each radius uses its own arrangement.

[The independent verifier](../../devtools/benchlab/joint_partition_reference.py)
rebuilds the cuts from the extreme points and checked edges of verified
whole-hull power cells. It reconstructs every cap fragment and original
opening from all-atom clearance. It also matches the individual selected
subsets and the connected pieces each leaves. The offset and wide-arm
tests cross-check volumes with independent box integrations. The Y and
surface volume bounds use the native fractional integral.

The starting [protocol](../../docs/content/benchlab/synthetic/branched_tube_y/boundary_alternatives_protocol.md)
covers both graph thinning orders. Following the first topology results,
the earlier verified initial band was added as an explicit control at
2.4 Å. Its original stations and bounded central volume were already
[frozen](joint_physical_partition.md#reproduction-and-acceptance). This
is a follow-up comparison with a known positive case.

## Evidence and decision

The two radii in the Y show why agreement in the center volume cannot
establish that each branch has been separated. At 2.35 Å all eight
alternatives retain three singly opened arms, but the candidate central
pieces disagree. Some partitions enclose additional pieces without
mouths. Their pairwise symmetric differences range from 0.043 to
8.387 Å³. Keep all pieces and the original mouth assignments. At 2.4 Å
the two thinning orders enclose the same central support across their
ties while leaving two original mouths together. The first band does
separate each arm. The two central extents overlap by 20.198 Å³ and
have a symmetric difference of 51.027 Å³, so neither contains the
other. Report the opening grouping alongside the volume and any
additional pieces.

The offset control distinguishes an unavailable station from actual
closure at a different probe radius. The wide-arm control distinguishes
reselecting a patch from moving the surface where its distal support
starts. The paired wall and bypass paths require their declared
height-restricted section to distinguish wall apertures. Even two
pieces separated within the hull can share one original opening.

For a future automatic choice, first require that the cut separate the
claimed arms and reach the common core. Keep distinct admissible extents
as alternatives with their exclusive volumes. A quantitative cutoff for
collapsing near-equivalent geometric extents needs its own family-specific
evidence before admission. Localized wall passes also need the wall
support and physical cap in their definition. Results here stay as
evaluations of the parent while typed containment and validation across
families remain open.

## Reproduction and resources

Run from the checkout under `MolI_dev@3.14`. Use one worker and
SciPy/Qhull triangulation. Each comparison is replayed under both strict
capture backends. The independently checked Y certificate for 2.40 Å
is available in the shared BenchLab area. For the 2.35 Å case the
shared certificate preserves the checked power cells from the original
PDB and received probe radius. Developers in `moli-users` can reuse
both. The stable receipt records the two inputs separately.

```bash
D=/fast_data_2/MolI/topomt/local_data/benchlab
Y240="$D/catalog-topology-2026-12-05/branched_tube_y/2_4/certificate.json"
Y235="$D/boundary-alternatives-2026-12-21/branched_tube_y_2_35_certificate.json"
python -m devtools.benchlab.boundary_alternatives_study y240 y240.json.gz --certificate "$Y240"
python -m devtools.benchlab.boundary_alternatives_study y235 y235.json.gz --certificate "$Y235"
python -m devtools.benchlab.boundary_alternatives_study offset offset.json.gz
python -m devtools.benchlab.boundary_alternatives_study wide wide.json.gz
python -m devtools.benchlab.boundary_alternatives_study surface surface.json.gz
```

The checked record digest of the 2.35 Å certificate is
`b5fc71bea872af97b80719c6bc3fb58f46ab01550d78b9a985dc35a4011476b7`.
Its file SHA-256 is
`7767c3cb9e67b0a3c152080cc2ffc78c63984ded25f0bafab9e741e3ef3be409`.
Keep it for the next comparison of fork delimitations under #179 and
review its continued use when that family is qualified.
The corresponding 2.40 Å digest is
`afb0dccf53514471a997fb42510c778434dbc90b67479284a21556b0e41a47f0`.
The isolated Rust companion has SHA-256
`277930f7bfd12d4255ca863c30c0a73b752702615ed99e9d45ec64631c075c83`.
Use `--backend rust` with that companion and compare the resulting
archives byte for byte. Each archive declares its length and volume units.
All measured volume widths meet the `1e-9 nm³` comparison budget.

On Ixtlilton, the eight Y alternatives at 2.35 Å used 5.6–6.0 s for
the common topology, 53.6–55.3 s for fractional volumes and 12.9–14.0 s
for independent replay from the existing certificate. Producing that
certificate took 166 s. Peak RSS of the overlay with verification was
about 315,000 KiB. The six alternatives at 2.40 Å including the
initial band used about 4.6 s for topology, 46–48 s for fractional
volumes and 12–13 s for independent replay. The wide-arm overlay took
about 0.25 s plus about
1 s for its volumes. Its independent build and replay took 27–29 s.
The open offset case took roughly 22–23 s including its independent
reference, and the surface case about 2.7 s. The SciPy/Qhull mesh and
wet and dry capture fingerprints remained intact.

| Replay | SHA-256 |
| --- | --- |
| [Y at 2.35 Å](../../docs/content/benchlab/synthetic/branched_tube_y/boundary_alternatives_235_v1.json.gz) | `33fc315b447bb0bddd1240619f16fe2233c9b075b4790082889dfd157c3c6c63` |
| [Y at 2.40 Å](../../docs/content/benchlab/synthetic/branched_tube_y/boundary_alternatives_240_v1.json.gz) | `800f0d3524ed582d97be68a405b59727e525755b614e9670530dfb661a42a2b3` |
| [Offset chamber](../../docs/content/benchlab/synthetic/chamber_with_two_offset_windows/boundary_alternatives_v1.json.gz) | `fe2507fca5e5d803404913ae6461f0bfcedab68baf972b0ce23a84538a6ec258` |
| [Wide side arm](../../docs/content/benchlab/synthetic/channel_with_wide_blind_side_arm/boundary_alternatives_v1.json.gz) | `833140fe86bef869d9ff80846302633e7f2038fb6ba175f9ebf20b44e337ddbe` |
| [Surface passes](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/boundary_alternatives_v1.json.gz) | `16882edb723372f528a69858c3cc78f9f9e80f0c9bc275a802dcd8fe48e27066` |
