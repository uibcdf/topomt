# Direct terminal incidence and physical localization

21 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[#37](https://git.uibcdf.org/MolI/topomt/issues/37) ·
[#38](https://git.uibcdf.org/MolI/topomt/issues/38).

The [BenchLab study](../../docs/content/benchlab/synthetic/unequal_arm_junction/incidence_gate.md)
applies the same direct-incidence criterion to existing physical
partitions. Each original mouth must remain in one distinct arm.
A proposed center has no original opening and directly meets each arm
across a positive-area fragment of a blocked free patch. Membership on
additional enclosed pieces is recorded separately.

Group equivalent supports by their parts in the shared arrangement.
Preserve the intersection, union and disputed portion of the remaining
centers, with volume bounds on those disjoint parts. An independent
box or landmark is used after admission to check what was selected.
The closed physical center at a different radius belongs to a different
capture. No relation or feature ID is assigned by this experiment.

## What the transfers establish

- **Unequal and narrowed forks.** The physical criteria admit 15 of 18
  proposed cuts and leave two candidate extents in each geometry. The
  two-mouth matched bend abstains. Opening incidence remains stable
  when the distal arm is narrowed. The two central sets both include
  the independent origin. Their common region has the same volume as
  the reference voxel. It shares 4.310271 Å³ with the voxel, missing
  0.518058 Å³ and including a different 0.518058 Å³.
- **Staggered chamber variants.** All four opening groupings and named
  volume assignments match the independent reference in each variant.
  The existing local checks shrink the disputed volume from 6.894668
  to 2.770274 Å³ in the wider model. In the tighter model all four
  survive, with a disputed volume of 6.076491 Å³. The closure replay
  at the middle and late probes recovers the previous independent
  witness partitions and complete opening-count inventories. At the
  middle probe the section coverage and east segment prove the
  tighter model has no common probe radius with the desired two
  witness states.
- **Localization check on the Y.** The initial-band extent at 2.40 Å
  separates the arms and contains the construction origin. At 2.35 Å
  three smaller satellite pieces pass the same incidence check. Each
  contains the minimum-total-hop graph witness and misses the reference
  origin. The witness sits 4.445 Å from the origin at both tested
  radii. On the unequal and narrowed forks the graph-witness check
  accepts both already admitted extents. The [follow-up protocol](../../docs/content/benchlab/synthetic/unequal_arm_junction/core_witness_protocol.md)
  keeps the original inputs frozen and measures membership without
  ranking the alternatives.

The topological rule is ready for use as a check on these candidate
cuts. It cannot qualify a center's physical localization on its own.
Combining it with the single minimum-total-hop witness still permits
the wrong location. Keep both the topology and independent
localization criteria in #179. The next test should derive and freeze a
physically localized candidate from the three approaching corridors,
then compare alternative frontier families on the same inputs and on
a reserved junction. Examine physical distances and wall support
before adding a narrower selection rule. Keep the chamber's local
window evidence and radius counterexample separate.

## Reproduction

Use the [study runner](../../devtools/benchlab/terminal_incidence_study.py)
in `MolI_dev@3.14` and one worker. The graph captures use SciPy/Qhull.
The separate rational clipping starts with verified full-hull
certificates and checks every allowed portal and its attached parts.
The Y witness replay reuses all verified cut selections and checks
that the observed partitions agree with the frozen arrangement before
scoring the new anchors.

```bash
python -m devtools.benchlab.terminal_incidence_study unequal unequal.json.gz --write-certificate unequal-proof.json
python -m devtools.benchlab.terminal_incidence_study unequal unequal-rust.json.gz --backend rust --certificate unequal-proof.json
python -m devtools.benchlab.terminal_incidence_study y y.json.gz
```

Use the same certificate procedure for `narrow`, `bend`, `wide`
and `tight`. The exact certificates are also available to `moli-users`
under `/fast_data_2/MolI/topomt/local_data/benchlab/terminal-incidence-2026-12-21/`.
Use `--certificate` with the corresponding file below. Keep these
files for the physical localization study and review their retention
when #179's localization gate is resolved. The checked record hashes
are in the independent reference and in each replay.

| Shared certificate | File SHA-256 |
| --- | --- |
| `unequal.proof.json` | `41f774a38d811641b59922d3162928f4586f208dd8fd8c345931aab32ce925ae` |
| `narrow.proof.json` | `140a4d2a1033e2fa39df6ce316572d110dc692d80f9277cf1e41ebd134f5c134` |
| `bend.proof.json` | `54af498b0891f5e82fc3311b62ceeda61d19c81247dadcbac9001345cd88dae5` |
| `wide.proof.json` | `62d21034d3e8741a702a316e8338e8f6092ffeb4cea5b52bbbc5438aefc3dc01` |
| `tight.proof.json` | `83288b450f573da97f9c84c3e73fbb84f1693193c6710634d660555a3494ddb5` |

The Rust companion SHA-256 is
`277930f7bfd12d4255ca863c30c0a73b752702615ed99e9d45ec64631c075c83`.
Both capture backends produced byte-identical archives. Measured
intervals meet the `1e-9 nm³` width for these cases. The capture
and its registered feature inventory remain available in the same
frame and retain their original identities.

On Ixtlilton, generating the exact whole-hull certificates took
42–46 s for the fork controls and 22 s per staggered chamber.
With existing certificates, the 19 alternatives on each fork
took about 7–8 s for the common cut arrangement, integral and
independent replay. The four registered alternatives on each chamber
took about 7 s including the independent check. The topological
witness replay of both Y radii took about 17 s. Peak RSS among the
compared cases was about 310,000 KiB.

| Replay | SHA-256 |
| --- | --- |
| [Unequal fork](../../docs/content/benchlab/synthetic/unequal_arm_junction/terminal_incidence_v1.json.gz) | `353e5a64eb4d4ea82dfe1bf94b3e58a0db8fe0ee6fd5c26ede818cd28a6f49df` |
| [Narrowed fork](../../docs/content/benchlab/synthetic/junction_with_narrow_arm/terminal_incidence_v1.json.gz) | `2aaffdba585a8f6bdd5d543dc0ee0d9ac73d844c1c6f3b2ac73fc2715bda09e3` |
| [Bend](../../docs/content/benchlab/synthetic/matched_lattice_bend/terminal_incidence_v1.json.gz) | `da6d6044d0b03555bffc09a0ca80cd9b72d0c69e6a8f56459d1f87cf15781456` |
| [Wider chamber](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/terminal_incidence_wide_v1.json.gz) | `79e3ee43ee2e1fc777969a438b141e2435834616bb8688f78a38ed55b1942af9` |
| [Tighter chamber](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/terminal_incidence_tight_v1.json.gz) | `0d85bef11d6c983fdda7c8280c50fd8e535d10de648dbf22ddda7afcf1b4b5dc` |
| [Y at two radii](../../docs/content/benchlab/synthetic/branched_tube_y/terminal_incidence_v1.json.gz) | `d7e25896096e1372eb87a9f282d11ca7e40d24fb8cc1b08af031e66efe940364` |
