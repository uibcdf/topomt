# What can a researcher learn from a topographic feature?

**26 December 2026.** Design review for [the static delivery route](topography_implementation_route.md#delivery-evidence-and-transition-to-proteins)
and [regional physicochemistry](pending_proposals/topographic_physicochemistry.md).
TopoMT source baseline `5aa8407e`. This review reads original results already
in the repository. It leaves the DFND rules, default method and public API
unchanged. No new protein detection, server submission or matched benchmark
was performed.

Consider a channel with two chambers. An investigator wants to choose
which chamber to inspect first. A useful answer shows where each chamber
is, which probes can reach it, what each wall presents and where the
evidence is incomplete. Selecting a patch should reveal the atoms and
measurements behind it. Comparing a fragment pose is a separate step.

## What the current reader can recover

Run from the checkout in `MolI_dev@3.14` with a single worker.

```bash
python -m devtools.provider_observations
python -m pytest --receptor=llm devtools/tests/test_provider_observations.py
```

The [replay](../devtools/provider_observations.py) selects one capture per
family. For fpocket it binds the original 1TCD files to their PDB after
checking serial order, saves the new files record and reads it back.
For the other families it reads the saved run with its recorded source.
The [control](../devtools/tests/test_provider_observations.py) blocks new
subprocesses and socket connections. It also inspects the two sides of the
PISA interface and the properties of MOLE layers.

One serial CLI replay on Ixtlilton in `MolI_dev@3.14` (Python 3.14.10)
took 16.59 s and peaked at 433,108 KiB RSS. This includes Python startup,
file handling, source validation and inspection. It measures neither
detection speed nor an end user's time to compare two methods.

All 14 families returned records through
[`load_provider_output`](../topomt/load_provider_output.py). The 235 records
span different inputs and questions. Counts are useful for checking replay.
They have no common denominator for evaluating detection. Each row below
describes the selected example. The JSON identifies the run, the backend
and the recorded version fields where available. It lists the union of
measurement and geometry names per record kind. A field can occur on only
some records.

| Original result | Observed records | Evidence available to the reader | What to carry into the design |
| --- | --- | --- | --- |
| [fpocket](fpocket4/overview.md) | 23 pockets | Alpha spheres, lining atoms and 19 attributed measurements including polar atom percentage, polarity score, polar SASA and druggability score | Let a user inspect the population, definition and units behind each number. |
| [Pocketeer](pocketeer/overview.md) | 2 pockets | Volume, score, spheres, sphere-defining atoms and atoms of pocket residues | Offer separate selections for a residue context and the individual atoms facing a region. |
| [AlphaSpace2](alphaspace2/overview.md) | 13 pockets | Alpha spheres, beta sites, membership, nonpolar space, scores and occupancy fields | Preserve the hierarchy and local contributions. Check for an actual binder before interpreting occupancy. |
| [pyCASTA](pycasta/overview.md) | 5 pockets | Tetrahedron vertices, representative point, depth, mouth area and perimeter, score and volume | Distinguish a point for annotation from a point with demonstrated clearance. Keep the route to raw ranking terms. |
| [CASTpFold](castp/overview.md) | 42 pockets, 22 mouth aggregates | Solvent-accessible and molecular-surface areas and volumes, mouth multiplicity and aggregate lengths and areas | Show the surface convention and multiplicity. A grouped record cannot localize each opening. |
| [pyKVFinder](pykvfinder/overview.md) | 12 cavities | Grid points, volume, area, original residue and frequency tables | Link a surface property to its spatial support and expose the scale and sampling policy. |
| [GHECOM](ghecom/overview.md) | 41 pockets | P-mode grid clusters, point counts and grid width | Ask separately what fits, what can enter and what lies close to the wall. Preserve both probe radii. |
| [P2Rank](p2rank/overview.md) | 5 sites | Predicted centers, scores, probabilities and surface atom labels | Keep a prediction as a spatial hypothesis. Report zero, one or several compatible features and the matching rule. |
| [CAVER](caver/overview.md) | 47 channels | Ordered centerlines, local radii, bottleneck, throughput, length and curvature | Compare paths from the same origin. Let the investigator choose between alternatives and inspect the limiting segment. |
| [MOLE](mole/overview.md) | 13 cavity records including voids, 2 channels | Mesh vertices, tetrahedral volume, three radius profiles and original layer properties | Show radius, local chemistry and contributing residues along a path on a common distance axis. |
| [HOLE](hole/overview.md) | 1 channel | Sampled centers, signed clearance and minimum radius | Distinguish the minimum over samples from a continuous path bound and the best attainable clearance across paths. |
| [MoloVol](molovol/overview.md) | 5 cavity records | Region centers, accessible and occupied volumes in a two-probe calculation | Label center space and probe-body reach separately. Require matched domains before comparing their volumes. |
| [POVME](povme/overview.md) | 1 region | Retained points and grid volume inside a declared region of interest | Let a user follow a supplied region independently of automatic feature detection. Preserve a measured zero and missing support separately. |
| [PISA](pisa/overview.md) | 1 interface | Two sides, per-residue data, contact groups, buried areas, model energies and their provenance | Show each participant's contribution and the averaging convention. Keep surface burial, contact and binding interpretation separate. |

Six of these examples carry nonempty source atom indices on their records.
Their roles differ even within those six. A PISA record indexes reported
contact atoms, a pyCASTA record indexes tetrahedron vertices and a
Pocketeer record indexes atoms of pocket residues. Of the remaining eight,
some preserve labels, meshes or point clouds. A missing source index map
cannot be interpreted as an empty physical wall.

The original measurement lives on the [provider record](../topomt/third_party/output.py).
Its raw fields can contain additional detail. For instance, MOLE stores
`Layers.LayersInfo` inside the original channel record. The normalized
profile length alone would conceal this information. Conversely,
[`get_topography`](../topomt/get_topography.py) offers a smaller set of
method-specific projections and native variants. Check the method and
backend before attributing a result to an original engine.

## Three lessons for the next implementation

### Which surface is polar?

There are several useful answers. fpocket counts polar atoms and separately
accumulates residue descriptors. AlphaSpace2 combines an element rule with
atomic solvent-accessible areas around alpha sites. pyKVFinder can project
a residue scale onto surface grid points and average it there. These choices
give different weights to an atom that faces two chambers. Our first DFND
question should be **how much of this particular wall presents a declared
property, and where?**

Use the [two-chamber study](../docs/content/benchlab/synthetic/two_chamber_tube/chamber_atom_roles.md)
at 2.15 Å. Give the four middle atoms, source IDs 4–7, a synthetic label A.
Give every other atom label B. These labels test spatial accounting only.
For each chamber, divide the contribution from A by the total on the same
support. Use the expanded wall for the boundary seen by the probe center
and the original sphere for contact on an atom. The conversion factor
is specific to each atom, `(R_i / (R_i + p))²`.

| Chamber | A by wall atom count | A by probe-center wall | A by original atom contact area |
| --- | ---: | ---: | ---: |
| Original, either side | 50.00% | 44.36% | 49.18% |
| Four buried sites, either side | 50.00% | 44.36% | 49.18% |
| Shifted throat, left | 50.00% | 43.95% | 48.77% |
| Shifted throat, right | 50.00% | 45.09% | 49.92% |

The count gives both asymmetric chambers the same answer. The two area
measures distinguish them. Counting carrier vertices would instead lose
all four A atoms on the buried-site mesh. The exposed wall is unchanged.

Even the **order** depends on the question. A possible view of the shifted
throat at 2.15 Å would show these rows for the same selected atoms.

| Chamber | Wall contributed by A | Total probe-center wall | Fraction A |
| --- | ---: | ---: | ---: |
| CHM-1, left | 12.48 Å² | 28.39 Å² | 43.95% |
| CHM-2, right | 9.55 Å² | 21.17 Å² | 45.09% |

The left chamber presents more A in absolute area. The right has the
larger fraction. A reader should be able to sort either column and select
the contributing atoms without recomputing DFND. A label alone gives no
reason to prefer either chamber for a particular fragment.

Now withhold the label of atom 4 on the left shifted chamber. The known
labels cover 89.01% of its probe-center wall. A covers 37.03% of that
known area. Over the whole wall, the fraction compatible with the missing
label ranges from about 32.96% to 43.95%. The uncertainty from an unknown
identity has a different origin from numerical integration error.

Reproduce the rounded values from the frozen per-atom intervals. Midpoints
are sufficient for displaying this example. A production calculation must
retain the bounds and handle zero or unresolved denominators explicitly.

```python
import gzip
import json
from pathlib import Path
from statistics import mean

root = Path('docs/content/benchlab/synthetic/two_chamber_tube')
cases = json.loads(gzip.decompress((root / 'chamber_atom_roles_v1.json.gz').read_bytes()))
for case in cases['cases']:
    for chamber in case['chambers']:
        wall = set(chamber['wall_atom_indices'])
        middle = wall & {4, 5, 6, 7}
        print(case['case'], chamber['feature_id'], f'count {len(middle) / len(wall):.2%}')
        for field in ('wall_nm2', 'contact_nm2'):
            weights = {i: mean(chamber['atoms'][str(i)][field]) for i in wall}
            total = mean(chamber[field])
            area = sum(weights[i] for i in middle)
            fraction = area / total
            missing = weights[4] / total
            print(field, f'A {100 * area:.2f} of {100 * total:.2f} Å², {fraction:.2%}')
            if field == 'wall_nm2':
                known = 1 - missing
                print(f'Without atom 4 label, coverage {known:.2%}, '
                      f'A among known {(fraction - missing) / known:.2%}, '
                      f'A overall [{fraction - missing:.2%}, {fraction:.2%}]')
```

The next spatial control has equal area fractions by symmetry. On the
[square middle ring](../docs/content/benchlab/synthetic/two_chamber_tube/input_v1.json),
mark **4 and 5** in one copy and **4 and 7** in another. One pair sits
along an edge and the other across a diagonal. A user should be able to
see the difference. Establish adjacency of actual surface patches before
claiming a connected chemical patch. Proximity of the atom centers alone
does not settle that question.

**Follow-up.** The [two-chamber control](DFND/feature_wall_areas.md#connected-wall-patches)
now separates the pairs by arc connectivity. A [group polarity study](DFND/feature_wall_areas.md#polarity-of-the-groups-facing-a-chamber)
reverses the order of the two chambers by changing the residue scale,
and in a separate control by changing the weighting. [Pose occupancy](DFND/resident_pose_evaluation.md#what-the-tube-measures)
uses the empty space inside the resident tetrahedra or the portion on
one side of a registered axial cut. Keep the original AlphaSpace2
observables and their definitions when reading a provider result.

### Where does the limiting chemistry occur?

For a chosen route, put clearance, distance along the route, contributing
atoms and the coverage of their annotations on the same abscissa. MOLE's
layer record is a useful model for inspection. CAVER and HOLE make the
radius profile a useful starting point. A route profile, the surface of a
chamber and the entire channel have different supports.

Compare the [returning arm](../docs/content/benchlab/synthetic/channel_with_rejoining_side_arm/index.md)
with a [blind arm](../docs/content/benchlab/synthetic/channel_with_blind_side_arm/index.md).
Require the same endpoints and declared path objective. A nearby lining
atom can belong to the side arm. To assign it to a route segment, retain
the spatial rule, handle shared contributions and check that the result is
stable to resampling of that same route. A sampled minimum alone cannot
certify the segment between samples.

**Follow-up.** The [matched arms](DFND/route_chemistry.md#what-changes-when-the-right-gate-closes)
have the same radius profile on their direct routes with different
limiting atoms. The [group control](DFND/route_chemistry.md#different-atoms-of-the-same-group)
changes the distribution of hydrophobic matches while keeping the
global share fixed. Both studies use the supplied route and native
measurements. They leave matched provider comparisons open.

### Which partner contributes what?

The two PISA sides in the saved example expose buried areas of
112.64357282 and 138.82050149 Å². The reported interface area is
125.73203716 Å², the mean to the displayed precision. A single interface
area would hide the asymmetry. The reported contact list answers a
separate question about pairs of atoms.

In TopoMT, show contributions by participant to a named footprint or
wall, its uncovered part and overlaps. Keep the union once in the total.
Use the [two participants in one bank](../docs/content/benchlab/synthetic/fused_bank_participants/index.md)
and [contact-only interface](../docs/content/benchlab/synthetic/contact_only_interface/index.md)
to challenge the assignment. A dry bank cannot identify the two participants.
A projected footprint and a change in solvent-accessible area have
different definitions. Follow the [BindingMT handoff](binding_interface_native_catalogue_plan.md)
for partner-dependent burial, interaction models and assembly interpretation.

## A first result that helps the user decide

The [current reader](../docs/content/user/reading_topography.md) exposes a
feature map, type counts and detailed queries. A new user must already know
that a continuous passage calls for `method='dfnd'` and
`connectivity_policy='shared_faces'`. The current default is native
Pocketeer. Make that choice and its effect visible in examples and every
saved comparison. Any default change needs the existing policy review.

Start the usability review from a **single** captured result. Request a
second calculation only when the scientific question changes.

1. **Find and select.** Show one row per finding with ID, family, parent,
   probe, physical openings, availability of spatial support and the
   method. Let the reader distinguish an internal portal, an exterior
   opening and a registered Mouth. Name the reason for an empty result.
2. **Inspect one finding.** Select a chamber in the table or viewer and
   recover the same source atoms, wall contributions and uncertain values
   in Python. Put amounts, units, denominator and coverage beside any
   fraction. Let the user select the unknown part of the wall.
3. **Compare.** Keep the source frame fixed. Change one probe or choose one
   original provider result. Locate a common region or anchor before
   comparing numbers. Show alternatives and unmatched findings. Retain
   the exact question, engine, version, parameters and original output.
4. **Explain.** Let an expert trace each displayed number to an atomic
   contribution, a geometric witness or a provider field. A user should
   be able to save and reopen this evidence without a live engine.

Test this with two tasks. Ask a first-time user to find the atoms lining
both chambers and explain why four buried atoms do not touch either.
Then ask them to distinguish two interface participants in a single dry
bank. Record the answers, elapsed time, operations, detours into DFND
internals, and whether the saved result gives the same answer. A fast
route that yields the wrong selection fails the task.

Follow the [cost protocol](DFND/wet_feature_delivery.md#cost-and-reuse).
Keep the initial inventory cheap. Compute the requested wall once and
reuse compatible per-atom contributions for alternative labels. Invalidate
the geometry if the state changes radii, coordinates or selection. Benchmark
time to first result, time to answer one question, repeated queries,
memory and saved recovery separately. Compare the same answer and precision.

## Order of work and evidence needed

1. **Now.** Under [#151](https://git.uibcdf.org/MolI/topomt/issues/151),
   test the wall example above using supplied labels, including unknowns
   and empty support. Keep whole-residue and whole-atom summaries from
   [the existing helpers](../topomt/tools/features/pockets/physicochemistry.py)
   distinct from a wall measurement. MolSysMT owns molecular annotations.
   Start with an explicit annotation source and state. Preserve geometry
   when annotation is unavailable.
2. **Static synthetic controls.** Check identities and containment under
   [#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
   [#38](https://git.uibcdf.org/MolI/topomt/issues/38). Separate geometric
   fit from contacts or occupied volume in a supplied pose under
   [#39](https://git.uibcdf.org/MolI/topomt/issues/39). Compare methods at
   [equal observables](pending_proposals/dfnd_comparable_observables.md) on
   [separated gates](pending_proposals/dfnd_separated_gates_comparators.md).
   A pair of detected pockets by itself cannot establish or refute a detour.
3. **After static and synthetic acceptance.** Start with the archived
   [1CRN registration and 2LYZ mouth discrepancy](pending_proposals/dfnd_2lyz_mouth_comparison.md).
   The later [held-out fragment study](pending_proposals/dfnd_fragment_subpocket_accessibility.md)
   tests the added value of access over volume and a detector score.
   Freeze candidates before looking at poses. A parent score alone ties
   across all its children. Assess missing candidates separately from
   ranking and hold out whole protein families. No affinity or general
   performance claim follows from this review.

## Source notes and limits of the replay

The [local source inventory](engine_references.md) records the checkout
locations. The following notes identify the inspected files. They explain
design choices. A checkout revision alone does not identify the producer
of an archived run.

| Reference | Where to inspect the operation |
| --- | --- |
| fpocket `4bb0d8447f62` | `src/descriptors.c` counts atoms above an electronegativity threshold of 2.7 and accumulates amino acid terms separately. `src/pscoring.c` defines `drug_score_pocket`. |
| Pocketeer `d5fc4665923f` | `src/pocketeer/core/scoring.py` uses a logistic combination of residue and sphere counts, volume per sphere, mean radius, mean sphere SASA and aromatic residue fraction. The saved run has the distinct API identity below. |
| AlphaSpace2 `1283f73db757` | `alphaspace2/Snapshot.py` assigns alphas to beta clusters and propagates contacts. `functions.py::_getNonpolarRatio` uses an O/N/S rule and SASA, and `Cluster.py` exposes local and aggregated properties. |
| pyCASTA `f3418f38cd3d` | `src/pycasta/ranking.py` combines volume and logarithmic flow-step and connectivity terms. Local untracked results were excluded. |
| CastpFold `766326ec9825` | `public/submit_calc.php` invokes a separate server pipeline. Inspect the [retained fields](third_party_attribute_origins.md) and source-bound files for this review. The server kernel was unavailable for inspection. |
| pyKVFinder `20add3537319` | `pyKVFinder/grid/hydropathy.py` and `C/pyKVFinder.c` expose pointwise and average scale values. The [current runner](../topomt/third_party/pykvfinder/runner.py) requests a smaller set of options. The saved run used compatibility build 0.9.6+uibcdf.2. |
| GHECOM 2026/08/17 | `ghecom-src-20260817/src/ghecom.c` distinguishes contact mode P and non-contact mode p. The [reader](../topomt/third_party/ghecom/parser.py) handles P here. |
| P2Rank 2.5.1 and CAVER 3.02 | Local distributions, P2Rank README, saved tables and the [site](../topomt/third_party/p2rank/parser.py) and [channel](../topomt/third_party/caver/parser.py) readers. Neither algorithm was audited from source. |
| MOLE `fe0e84582a6b` | Webchemistry `AppsAndServices/Tunnels/WebChemistry.Tunnels.Core/TunnelLining.cs` records backbone and other lining, local minima, distance limits and layer chemistry. |
| HOLE `a8eaf6121ba6` | `src/hole.f` describes stochastic optimization on successive planes. The [reader](../topomt/third_party/hole/parser.py) keeps sampled and midpoint evaluations distinct. |
| MoloVol `76693ae9c2b4` | `src/cavity.cpp` separates core and shell internally. Preserve the occupied and accessible columns of the [reported cavity table](../topomt/third_party/molovol/parser.py). |
| POVME `8a9f1973c25e` | `povme/pocket/volume.py` constructs inclusion and exclusion grids. The [serial capture](specialist_provider_checkpoint.md) used 2.2.2+uibcdf.1. |
| PISA `6d6f7d09ea5b` | `pisalib/pisa_interface.cpp` averages the two side areas and resolves contact classes. The [reader](../topomt/third_party/pisa/parser.py) retains the supplied-assembly context. |

The Pocketeer archive records module version `0.3.0` and distribution
version `0.4.0` in the **same run**. Its `api_sha256` matches
`src/pocketeer/api.py` at `f59cd12fbe17` (tag `v0.4.0`). The consultation
checkout `d5fc4665923f` reports the same two versions but has different
API bytes. The [handoff](pocketeer/pharmacophore_handoff_checkpoint.md)
documents the original comparison. This distinction alone says nothing
about score differences.

OpenCASTp is a separate comparator. Its local `src/opencastp/result.py`
at `a5422a58f834` exposes mouth triangle atom triplets and on-demand
per-atom contributions to global space filling. The latter have a different
support from a single chamber wall. The inspected file was unchanged in
the working tree. The [existing pilot](DFND/corrections/protein_pilot.md)
records the actual producer for its own comparison.

Two older fpocket handoffs lacked the current full-source binding protocol.
The earlier CASTpFold `scientific/castpfold-nm.zip` in
`castp_source_bound_20261106.zip` was rejected with a chemical-state
context mismatch. The panel uses the explicit fpocket files import and
the separately prepared CASTpFold `qualified` example. No original record
or source check was changed. See [persistence](provider_persistence_checkpoint.md)
for the scope of recovery. The [fidelity plan](third_party_results_plan.md)
and [comparative findings rules](comparative_findings.md) retain their
own evidence requirements.
