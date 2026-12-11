# TopoMT project audit, 11 December 2026

**Decision at [423a8d3](https://git.uibcdf.org/MolI/topomt/src/commit/423a8d336f367af0e9ea8d7c536c1e2afaaad5fb).**
Keep working on the strict graph. Test when an existing measurement has
enough information to locate a boundary and when it should abstain. Give
priority to the competing mouth and throat events in [#179](https://git.uibcdf.org/MolI/topomt/issues/179).
The [live handoff](DFND/notebook_laboratory_checkpoint.md#where-to-resume-implementation)
records progress after this review. This snapshot does not change a public
default, classification or issue disposition.

## What a scientist receives

There are three choices behind an apparently simple request to find a
channel. The [dispatcher](../topomt/get_topography.py) selects native
Pocketeer by default. Explicit DFND uses [local capacity](../topomt/dfnd/api.py)
unless the caller selects shared faces. Only the latter retains the strict
graph needed for [component analysis](../topomt/dfnd/component_analysis.py).

I repeated the [reader's tube example](../docs/content/user/reading_topography.md)
at 1.4 Å in frame zero, changing only the connectivity keyword. The table
counts all registered features in the result, including all parents' children.

| DFND call | Parent features | Mouth children | Strict graph |
| --- | --- | ---: | --- |
| Omit `connectivity_policy` | 1 Channel, 5 OpenConcavity, 1 Groove | 8 | absent |
| `connectivity_policy='shared_faces'` | 1 Channel | 2 | present |

The [independent tube reference](../docs/content/benchlab/synthetic/thin_tube_r35/index.md)
checks one continuous passage with two end openings. The local query
classifies transit components under a different criterion. Local counts
cannot stand in for a count of continuous paths. The [six-carbon control](DFND/corrections/README.md)
shows why this matters even for a single intervening tetrahedron.

**Recommendation.** Show both keywords beside the first example. Decide
the default detector and the default connectivity separately with the
maintainer. Before a switch, compare old and new results on the same inputs,
including filtered features, dry supports, linked children, saved provenance,
runtime and memory. Preserve an explicit route to reproduce older queries.

## Evidence and remaining risk

| Question | Evidence at this revision | What would settle the next question |
| --- | --- | --- |
| Does the probe have a path? | The [common replay](../devtools/benchlab/catalog_topology.py) checks the received model, region and hull-plane incidence, free witnesses, case-specific windows, expected public families and applicable dry-graph checks. The [independent validator](DFND/reference_validator_checkpoint.md) has separate topology and volume guarantees for specified inputs. | Match positions, individual exits and owner identities where several distinct openings share a plane. Equal counts or equal plane groups alone can hide a swap. Keep reference precision and native receiving separate under [#41](https://git.uibcdf.org/MolI/topomt/issues/41) and [#136](https://git.uibcdf.org/MolI/topomt/issues/136). |
| Can we delimit a feature inside a component? | [Three tubes](../docs/content/benchlab/synthetic/two_chamber_tube/adaptive_throat.md) give 47 correct assignments and one abstention among 48 non-seed carriers. One carrier vanishes at separation. [The graph search](../devtools/benchlab/adaptive_throat.py) requires disjoint mouth supports and one wet region per carrier. | A mouth can disappear before an interior cut. Check both orders and equality with the rule frozen. Then test a split carrier using region descendants. Never infer lineage from the four atom IDs alone. |
| Is the public name justified? | [Paired cubes](pending_proposals/dfnd_channel_wall_evidence.md) have one region and 49 matched openings each at 0.4 Å. One gives Percolating and no Mouth children, the other Channel and 49. Both measured transects have local exposure. | Separate the ability to inspect every raw opening from a claim of sustained lateral enclosure. Discuss the spatial extent required for Channel with the maintainer under [#180](https://git.uibcdf.org/MolI/topomt/issues/180). Preserve both observations. |
| Do graph statistics have a physical interpretation? | [Seven operations](../docs/content/dfnd/component_analysis.md) are usable in the public API. [#194](https://git.uibcdf.org/MolI/topomt/issues/194) records a previous Python 3.14 wheel exercise. Visits depend on injection and stopping rules. | Check independent region volumes and crossing areas including seams, hold out path observations, and calibrate a clock separately. Keep hop counts, equilibrium weights and visit frequencies distinct. |
| What else can Topography report? | [Promotion](../topomt/dfnd/api.py) carries source keys, classification and motifs. The [catalogue](DFND/feature_catalog.md) distinguishes raw dry banks and mixed lining evidence from reported findings. | For each promotion, require source-bound support, relationships and an ambiguity policy. Participant identity is necessary for an interface. Keep chemistry [#151](https://git.uibcdf.org/MolI/topomt/issues/151) and typed relations [#38](https://git.uibcdf.org/MolI/topomt/issues/38) separate from a geometric label. |

## How much has actually been tested?

- The [input catalogue](../topomt/data/synthetic/README.md) has 73 PDB files
  and 72 distinct ordered coordinate sets after parsing the atom fields.
  The legacy 2.5 Å tube and its canonical file encode the same positions.
  The [common test](../tests/test_benchlab_catalog_topology.py) currently
  exercises 33 of the 72 geometries at 75 profiles, plus two controls
  outside that denominator (open U and the uniform-radius shell).
  The other 39 lack this particular replay. Several have dedicated studies.
  There are 71 linked synthetic study directories and one historical
  redirect. Variants, analytic fixtures and notebooks are different units.
- In `MolI_dev@3.14`, the editable package resolved to this checkout
  from outside the tree and `python -m pip check` passed. Two disjoint
  selections passed **242 + 50 = 292 tests**. These include all 77 Python
  catalogue profiles, Topography, input binding and queries, the reader,
  component identity and analysis, saved provider outputs, specialist
  contracts and scientific attribution. The runs took 55 and 144 wall
  seconds on one CPU with peak RSS below 500 MiB each. The tests reused
  frozen references. They did not regenerate the independent certificates.
- Only Python was available through `available_dfnd_backends()`. Historical
  [Rust results](DFND/corrections/validation.md) remain scoped to their
  revisions. Require both backends explicitly at a grouped checkpoint so
  optional skips cannot be mistaken for parity. This audit did not run the
  full suite, new external engines, a fresh wheel or the platform matrix.
- **Source provenance needs a separate revision check.** The editable
  import reports `0.5.0+590.g8567b85.dirty` from the tracked
  [version file](../topomt/_version.py), even on the clean baseline
  `423a8d3`. The same environment's `importlib.metadata.version('topomt')`
  reports `0.5.0+581.gf36d4bc.dirty`. Neither identifies the checkout.
  The [packaging guide](packaging_and_environments.md)
  explains when that file is regenerated. Keep Ackredit's reported
  version intact and pair it with the source commit and input hashes.
  Check the installed version against the built artifact before release.
- The [two delivery tables](DFND/notebook_laboratory_checkpoint.md#implementation-progress-for-the-two-plans)
  count 4/6 geometric stages and 0/5 physical probe studies accepted.
  Stage 5 and several probe experiments have evidence. These fractions
  measure completed criteria. They cannot estimate predictive accuracy.

### Repeat the audit selection

Run sequentially with one numerical thread in the development environment.
The original runs used Pytest Receptor `1.2.3+6.g4687c72`. The first
selection includes 27 catalogue queries, the second the remaining 50.

```bash
python -m pytest --receptor=llm -p no:cacheprovider -q \
  tests/test_topography*.py tests/test_get_topography_api.py \
  tests/test_reading_topography.py tests/test_dfn_component_analysis.py \
  tests/test_dfnd_components_registry.py tests/test_dfnd_component_identity.py \
  tests/test_provider_output.py tests/test_provider_output_persistence.py \
  tests/test_specialist_provider_contracts.py tests/test_scientific_attribution.py \
  tests/test_benchlab_catalog_topology.py \
  -k 'not strict_catalog or (python and (cube or thin_tube or branched_tube_y or surface_groove))'
python -m pytest --receptor=llm -p no:cacheprovider -q \
  tests/test_benchlab_catalog_topology.py \
  -k 'python and not (cube or thin_tube or branched_tube_y or surface_groove)' --maxfail=1
```

## Order of work

1. **Try to falsify the boundary rule.** Place a competing closure on the
   original tube. Check both endpoints even when no separating probe is
   selected. The [previous experiment](../devtools/benchlab/adaptive_throat_study.py)
   only verifies accepted selections. Retain the same search and distinguish
   an unresolved assignment from an unoccupied region.
   [Follow-up completed after the audit](../docs/content/benchlab/synthetic/two_chamber_tube/mouth_competition.md).
2. **Test transfer before inventing another graph operator.** Use the
   staggered chamber with changed local crossings, the two offset windows
   and a split carrier. Freeze target, starting law and tie handling. Score
   correct, incorrect and unresolved assignments over all eligible regions,
   with incident links and independent spatial extent. Revisit the two Y
   cuts. If several cuts survive identical graph evidence, measure the
   smallest distinguishing spatial property on the disputed support.
3. **Make the catalogue decision.** Review #180 alongside the tube and
   groove, then apply stage 6 per supported result. Keep a component,
   a descriptor, a motif and a registered child independently queryable
   at their applicable levels. Require an example and explicit provenance
   for every new public finding.
4. **Expand independent coverage by failure mode.** Prioritize exchange
   of nearby exits, local extinction, blind versus returning routes and
   nearly coincident thresholds. Reconcile [tube and dumbbell issues](ISSUE_TRACKING.md)
   #135, #136, #139 and #143 against the exact policy and original input.
   Fewer available positions can leave more disconnected components.
   Use inclusion of accessible sets and their lineage to test monotonicity.
5. **Consolidate the engineering evidence.** Reuse the validated graph
   and analysis operations in the package, keep fixture construction and
   reference verification in BenchLab. Profile repeated probes and graph
   extraction separately before optimizing. The adaptive experiment pins
   Python, so its timing cannot estimate Rust or live trajectory throughput.
   The package and module descriptions still contain placeholders, and the
   README Python badge omits the 3.14 target. Align them at the next
   packaging checkpoint with [#74](https://git.uibcdf.org/MolI/topomt/issues/74),
   [#81](https://git.uibcdf.org/MolI/topomt/issues/81) and [#82](https://git.uibcdf.org/MolI/topomt/issues/82).
6. **Test added scientific value after synthetic qualification.** Prefer
   a matched observable on the two-gate control [#189](https://git.uibcdf.org/MolI/topomt/issues/189)
   to more adapters. Preserve provider versions, attribution and preparation.
   Later test whether accessibility improves held-out subpocket ranking
   over volume and detector score [#191](https://git.uibcdf.org/MolI/topomt/issues/191).
   Leave trajectories, MSMs and adaptive sampling behind stable static
   identities and split/merge handling.

The review used local source and evidence, the 108 open Forgejo issue titles,
selected issue bodies and recent #179, #180 and #194 discussion. Historical
numbers follow the [issue map](ISSUE_TRACKING.md). This is a prioritization
review, with no individual requalification of every provider or issue.
