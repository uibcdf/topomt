# Checkout and shared development data

## Where development files belong

| What the file is for | Where it belongs |
| --- | --- |
| Work intended for version control, including source, documentation, notebooks, portable test fixtures and curated study records | The checkout, with changes recorded on `main` or a temporary working branch in Forgejo. |
| Unversioned material developers need to reuse, including benchmark inputs, external fixtures and retained run evidence | One shared working copy in `/fast_data_2/MolI/topomt/local_data/` on Ixtlilton. Grant access through `moli-users` and reference it from the versioned study or development record. |
| Personal state, credentials, private records and provider installations with access or distribution restrictions | The authorized per-user area outside the checkout, under `/fast_data_2/users/<account>/` on Ixtlilton. Follow each provider's acquisition and distribution terms. |
| Regenerable, disposable work files used by a single checkout | An ignored directory owned by that task or tool, while it remains useful. Prefer managed site scratch for substantial transient output. See the [development resource lifecycle](development_resource_lifecycle.md) for retirement. |

Include portable fixtures in Git for checks intended to run from a fresh clone.
For checks that require shared inputs, document the required artifact identity
and access path with the workflow so a developer can recover the same data.
Use the established backup and recovery route for evidence that must be
recoverable. [MolI shared-data rollout](https://git.uibcdf.org/MolI/MolI/issues/73)

## Access and retention

Use the shared root directly for new data and point the owning study or report
to the relative data path, the input revision or checksum, and the obligation
that makes the material worth retaining. Use a separate named run or version
when a fixture or a set of results changes. For a run written by developers,
use a group-writable directory with group inheritance and `umask 0007`.
Check the mounted path and available capacity before copying a large data set.
Follow the site execution policy for concurrent storage use and retention.
[MolI SSD work directories](https://git.uibcdf.org/MolI/moli-storage/src/branch/main/devguide/ssd_storage_transition.md#work-directories--applied-by-diego)

The project root and its shared directories use group `moli-users` and mode
`2770`. Shared regular files use `0660` or `0770` when executable. The group
can collaborate on the shared tree. Preserve the bytes of named frozen inputs
and evidence, and qualify historical executables against their recorded
environment before using them again.

## Existing checkout-relative paths

The `cache/` subtree of the shared root mirrors the retained paths under
`.cache/` in the checkout. The [migration](#migration--2026-12-04) installed
compatibility links at the original paths. Historical reports and scripts can
therefore keep their recorded locations. For example, `.cache/dumbbell` in the
receiving checkout resolves to `/fast_data_2/MolI/topomt/local_data/cache/dumbbell`.
Use a separate ignored directory that resolves inside the checkout for local
temporary files. Treat a linked directory according to its actual destination
and ownership when writing or cleaning up.

In a new clone, use the absolute shared path or create a compatibility link
for the existing workflow. Run these commands from the TopoMT checkout.

```bash
mkdir -p .cache
ln -sT -- /fast_data_2/MolI/topomt/local_data/cache/dumbbell .cache/dumbbell
```

The shared `migration_2026_12_04/units.jsonl` records each migrated relative
path and its file, symlink and byte counts. The matching `manifest.jsonl`
records the SHA-256 of every regular file and the original target text of
every symlink. Use the corresponding entry when a local path contains a mix
of shared study evidence and private state. If a path already exists in a
clone, verify its content and ownership before replacing it with a link.

## Development environment and private data

Use a TopoMT checkout and the `MolI_dev@3.14` environment for development on
Ixtlilton. The pinned SDK and its Python dependencies live at
`.molsyssuite/` and `.molsyssuite-tools/` for the
[administrative checks](packaging_and_environments.md#bootstrap-the-administrative-sdk).

Keep browser state, private records and restricted provider installs in the
account's `0700` directory under `/fast_data_2/users/`. PISA is an optional
provider with a separately acquired executable and setup resources. Follow the
[PISA licence review](pisa/license_review.md) when evaluating wider access.

Liliana's receiving checkout links the PISA installation, browser profile,
private administrative and recovery records, and retained JVM crash log to
`/fast_data_2/users/liliana/topomt/`. On 2026-12-04 the relocation verified
1,965 files and 215,963,056 logical bytes before replacing 13 local paths with
links. The owner-only `private_relocation_2026_12_04.json` records the paths
and SHA-256 checks. The checkout's physical `.cache/` footprint fell below
1 MiB. The private installation reported PISA 2.1.2 and resolved the required
setup resources through its original path.

The receiving check imported the editable TopoMT from outside the checkout
using `MolI_dev@3.14` and verified the 245 shared links. It read the dumbbell
system and DFND receipts directly, through the receiving checkout and through
a newly created alias, with identical SHA-256 in all three locations.

## Migration — 2026-12-04

The inventory started from the research trees retained during the
[Forgejo receiving](forgejo_receiving_2026_11_20.md#private-local-assets) and
selected the scientific and technical evidence needed across checkouts.
The initial shared transfer kept browser state, private administrative records
and the PISA engine build in the checkout. The
[private relocation](#development-environment-and-private-data) later moved
those files to the owner's SSD workspace.

The transfer checks each source file and reads back the shared copy for
SHA-256 verification. It checks the local link and the source inventory
before removing the verified local duplicate. It preserves source-relative
paths, symlink targets and executable files. The manifest records the
completed mapping and the group's receiving modes.

The migration verified **52,550 regular files and 7,140,921,337 logical
bytes**, preserved nine existing symlinks and installed 245 compatibility
links. The checkout's local `.cache/` footprint fell from about 7,193 MiB to
213 MiB. The final audit checked the group and modes across the shared
inventory and read back representative AlphaSpace2, dumbbell, tube and
larger-validator evidence through the compatibility links.

| Manifest under `migration_2026_12_04/` | SHA-256 |
| --- | --- |
| `manifest.jsonl` | `f6a71257091d50ef145ded8e286c66e11616d8f629f987d4ba94c08648f12038` |
| `units.jsonl` | `826598884b1365cab1733003851e7a332562f850b34c3d1acfb478eb31e7fd2e` |

The serial transfer took about 575 seconds with a peak RSS of 194,316 KiB.
It limited copying to 16 MiB/s and readback to 32 MiB/s and checked host
pressure throughout.

## DFND comparison checkpoint

`benchlab/well-and-pore-2026-12-04/STATE.md` records where the deep-well and
long-pore comparison paused. That shared directory keeps the exact received
inputs, the native observations, the certified exterior covers and the
saved proposal for the well. Its `SHA256SUMS` verifies the 20 retained files.

The completed exact comparison is in `benchlab/well-and-pore-v1/`. This
bundle adds the accepted receipts and the full hull and power-cell proof for
the long pore. The deep-well proof remains in the original checkpoint. The
new `SHA256SUMS` covers 13 files and has digest
`ca7c6522d4197fca88c86ecb8b2857ad58024dc788e394ed9e3da835ca8a6e7d`.
The [laboratory checkpoint](DFND/notebook_laboratory_checkpoint.md#well-and-pore-strict-connectivity--2026-12-04)
records the verified classifications and their scope.

`benchlab/catalog-topology-2026-12-05/` retains the models, complete exact
power-cell proofs and accepted receipts for six slab, junction and U-shaped
profiles. It also keeps their native graphs from Python and Rust, witness
assignments, resource measurements and capture drivers. Its `SHA256SUMS`
covers 58 files and has digest
`e453bee9fdb7333086c31c038ac6d39b03c7acefc0a9280ddcc67ce49583ec85`.
The [laboratory checkpoint](DFND/notebook_laboratory_checkpoint.md#packing-branches-and-same-face-openings--2026-12-05)
describes the independently verified topology and the public replay.

`benchlab/conical-channel-2026-12-05/` retains the three tapered-tube models,
complete proofs, axial segments and native receiving from both backends.
Its `SHA256SUMS` covers 32 files and has digest
`71c113154adf40596e7d8d234f4fba90eaad3214cea8cc435c3bd56b9fb62d41`.
The [laboratory checkpoint](DFND/notebook_laboratory_checkpoint.md#tapered-tube-axial-reach--2026-12-05)
records the results and resource measurements.

`benchlab/mixed-radii-shell-2026-12-05/` holds both exact models, proofs,
anchors and native comparisons for the mixed and uniform shell. Its
`SHA256SUMS` covers 22 files and has digest
`8bc6e0e5b28216ca3c9a3fab775c67f2972fa4eb2eb4311c66684fc888332012`.
The [laboratory checkpoint](DFND/notebook_laboratory_checkpoint.md#mixed-and-uniform-shell-radii--2026-12-05)
records the scoped agreement on both radius assignments.

`benchlab/marginal-gate-sphere-2026-12-05/` contains the frozen shell models at
1.4, 1.4492 and 1.4493 Å, including the exact squared-distance threshold for
the smaller opening. Its `SHA256SUMS` covers 34 files and has digest
`8aacbfe780b936c984fb4a02c282531463e61ade2b9f6cfed1063d9f7bea79b4`.
The [laboratory checkpoint](DFND/notebook_laboratory_checkpoint.md#one-marginal-opening-closes--2026-12-05)
records the separate disconnection and closure observations.

`benchlab/edge-cavity-2026-12-05/` retains both corner profiles and the
certified path from the original hull face to its shared edge. Its
`SHA256SUMS` covers 28 files and has digest
`b75d974415144a01f984ab6c8edce63f973616f4e62b6f46241b13e8efca5802`.
The [laboratory checkpoint](DFND/notebook_laboratory_checkpoint.md#one-opening-across-a-hull-edge--2026-12-05)
records the opening and its public feature.

`benchlab/toroidal-void-2026-12-05/` retains both verified partitions,
the circuit and its axis cover at 0.53 Å, and the covered cut at 1.4 Å.
Its `SHA256SUMS` covers 35 files and has digest
`0363cdf6cae2357a143e77312d262bed7de9f7e5ac508e1d72eccbe00e80c065`.
The [laboratory checkpoint](DFND/notebook_laboratory_checkpoint.md#toroidal-winding-and-enclosure--2026-12-05)
records the exact results and measured comparison scope.

`benchlab/further-concavity-controls-2026-12-05/` contains the ten profiles
of the bent tube, plates, flattened cavity, cryptic chamber and percolating
block. It retains the complete proofs, paths and comparisons together with
their serial resource measurements. Its `SHA256SUMS` covers 147 files with
digest `fb78876204bdc6448b0f1d686e0fb1c2945ce21eeddc0a70ed34c17ce722c1f4`.
The [laboratory checkpoint](DFND/notebook_laboratory_checkpoint.md#five-further-concavity-controls--2026-12-05)
records the verified geometry and ownership for each profile.

`benchlab/closure-passage-island-controls-2026-12-05/` contains the twelve
profiles of the argon cube, asymmetric dumbbell, shell with unequal openings,
cavity with a solid island and surface groove. It retains the exact proofs,
anchors, raw Python and Rust graphs, serial stage measurements and the local
hull work limits used for the island. Its `SHA256SUMS` covers 182 files with
digest `8ffea7dc20eb794a5f50c76409df1d707ef2555baba3fa7c9a0f34ef5f1a1a6e`.
The [laboratory checkpoint](DFND/notebook_laboratory_checkpoint.md#five-cavity-and-passage-controls-2026-12-05)
records the topology and public receiving for the five units.

`benchlab/wall-opening-and-nesting-controls-2026-12-05/` contains the twelve
profiles of the narrow tube, two solid balls, shallow well, sparsely sampled
shell and concentric shells. It retains the exact cell and hull proofs, the
narrow-tube detour, the opening and region correspondence checks, both native
graphs and per-stage measurements. `SHA256SUMS` covers 190 files with digest
`1a147881d0979b3ee6efef9d29600ba86590bd748423623c9e6daaf5be980e9f`.
The [laboratory checkpoint](DFND/notebook_laboratory_checkpoint.md#narrow-passages-wall-openings-and-nesting-2026-12-05)
records the result and the limits used for each profile.

`benchlab/solid-boundary-and-helix-controls-2026-12-05/` covers ten profiles of
the solid ball, rough surface, separated hollow spheres, three-block junction
and helix. It retains the exact hull and cell proofs, distinct source-block
contacts, helical paths and opening correspondence, native graphs and stage
measurements. Its `SHA256SUMS` covers 166 files with digest
`811ce039e7ef7df1ee306529e6d702123ed7173ed53e102c8c319e96789e1b01`.
The [laboratory checkpoint](DFND/notebook_laboratory_checkpoint.md#solid-controls-wall-contacts-and-helical-passage-2026-12-05)
records the matched profiles and local work budgets.

`benchlab/thin-tubes-and-cubic-lattices-2026-12-05/` contains the 15 profiles
for the three thin tubes and the regular and displaced cubic lattices. It
retains the exact models and proofs, opening-window correspondence, carrier
wall and public family observations, both native graphs, the initial
comparator failure and the replay measurements. Its `SHA256SUMS` covers
274 files with digest
`bd61f7845d070ff2a084d86d51e922182c6473eb416a1e7aeaa97a03646dc2e7`. The
[laboratory checkpoint](DFND/notebook_laboratory_checkpoint.md#thin-tube-radius-series-and-cubic-lattice-windows-2026-12-05)
records the results and the remaining catalog coverage.
