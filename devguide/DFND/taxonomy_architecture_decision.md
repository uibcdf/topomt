# DFND observations and catalogue decisions

DFND separates **support identity**, **measured observations** and **names assigned by a catalogue**. The [native object model](object_model.md) defines the first layer, [the catalogue](feature_catalog.md) lists current predicates and [the public feature map](../../docs/content/user/feature_hierarchy_doc.md) shows what a reader can inspect.

## 1. Support identity

A component has a source support and a contextual key for one result. Its name may change with the probe without establishing that two observations belong to the same temporal track. Exact cell membership can also change when atoms move. Strict connected regions in one carrier may require face-incidence or frame-local witness information. The [identity contract](component_identity_contract.md) describes support keys, comparisons and trajectory correspondence.

## 2. Scientific observations

Retain geometry source, selection, radii, query policy, connected support, residence, wall count, boundary incidences and measurement definitions. Compute or retain derived values with their provenance. A raw record can carry its derived family for compatibility. Changing a catalogue rule must preserve the observations needed to re-evaluate the name.

## 3. Regional names

A resident region with zero native wall faces takes the neutral `Percolating` override. Otherwise residence and native exterior links distinguish enclosed regions and accessible depressions or passages. The local-capacity morphology can use occlusion, buriedness and elongation to refine single-link findings. `classify_topology` and `classify` implement these two decisions. Their [source](../../topomt/dfnd/classify.py) and the [method chapter](../../docs/content/dfnd/classification.md) specify the metrics, tie rules and limitations. A shape type is a catalogue interpretation. It does not identify the region's geometry, chemical character or biological function on its own.

## 4. Derived observations and relations

Keep typed support, measurement and catalogue identity separately inspectable in the native record. A public feature may expose a provisional chamber or throat descriptor on its parent. A distinct registry entry requires a promotion rule and suitable geometry. The [dumbbell](../../docs/content/benchlab/synthetic/dumbbell/index.md) exercises that distinction.

## 5. Access, naming and source policy

Inspect the method's exterior links, physical opening records and registered `Mouth` children separately. The [cubic lattices](../../docs/content/dfnd/classification.md) give a reproducible counterexample to inferring the third count from the second. The native wall count and a localized molecular interface have different scientific supports.

### Passage and confinement

**Decision with the maintainer, 16 December 2026, [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**
Use a hierarchy of evidence. Finite percolation and local confinement
can coexist. Measure and localize before assigning a more specific
name. Keep the current catalogue and compatibility IDs.

| Scope | Question and required support |
| --- | --- |
| DFND component | At the selected probe and frame, which regions connect inside the hull? Keep residence, opening incidence and dry neighbors alongside the finite component key. |
| Topographic feature | Which finding does `Topography` register? Retain its classification, support, method, provenance and eligible children. The same connected support can contain several distinguishable structures. Each additional promotion needs its own rule. |
| Motif | Where is a chamber, throat or junction in the parent? Keep provisional structures on their native support until localization and relations qualify them. |
| Evaluation | Which boundary sets communicate? Which route, objective and intervals exhibit lateral escape or enclosure? Attach measurements to the support they describe. Several routes may belong to one finding. |

**Finite passage.** Choose disjoint boundary portions A and B on the
original atomic-center hull. Use strict clearance and no exterior
shortcut. Intersect the finite owners of their free parts. A common
owner proves connectivity in this model. A single physical opening
can extend across both portions. Two adjacent windows need not be
opposite sides. Neither opening count, child count nor family supplies
the endpoints. A negative conclusion about a whole side requires its
complete free support. Keep the frame, probe and result key with all
IDs. Do not transfer this inference to local-capacity links, periodic
spanning or transport rates.

**Local confinement.** State the route and its objective, transverse
plane or slab, lateral target, length scale and probe. Separate entry,
interior, branches and terminal access. Report open, verified blocked
and unresolved intervals with their supporting paths or barriers.
An isolated closed section has zero length. A route-specific barrier
becomes obligatory for A to B only with a proof covering every bypass.
The [complete lattice](../../docs/content/benchlab/synthetic/simple_cubic_lattice/index.md)
supplies such a proof in a central band. The [paired partial lattices](lattice_exposure.md)
retain locally enclosed entrances alongside extensive direct escape.

**Bypasses.** [Virtual cuts](point_passage.md) test an explicit
set of crossings. A surviving path proves a bypass of the specified
section if the cut covers every way through it. Inferring a physical
barrier from disconnection also requires ruling out excess removals
or supplying a separate obstruction proof.

**Cost and scope.** The [public boundary query](boundary_passage.md)
and [BenchLab reader](../../devtools/benchlab/boundary_passage.py)
share the finite-owner intersection. The public query also accepts
source atom groups, checks the support and links both selections to
the feature registry. It uses the captured graph without rebuilding
the mesh. An empty selection is explicit. Use the original geometry to choose
complete sides. A selection cutting through a patch needs additional
geometry. Keep route checks optional. Try [stored witnesses](oblique_window.md)
or the [public section exit query](public_section_exit_results.md) first
when appropriate. A free ray identifies the original hull patch and
its role relative to the selected ends. Use the
[connected section and slab query](connected_section_access_results.md)
when the probe may have to turn. Its scope is the selected piece in
the supplied window, with contacts on the slab caps and original hull
recorded separately. A missed straight witness leaves the question open. Wall
and [structural shore areas on the selected slab](slab_boundary_results.md)
complement the escape result. Fractions, projections, angular maps and probe-size comparisons can
inform interpretation. None supplies a universal promotion threshold.
Routine DFND incurs no new work.

#### One-mouth morphology

Retain three questions for [#178](https://git.uibcdf.org/MolI/topomt/issues/178).
A trapping interval at a point requires a probe that still fits
there after all continuous routes to the hull are lost. A groove
candidate is an elongated furrow with opening exposure distributed
along its course. A cleft candidate has appreciable physical depth
and opposing walls. Those walls can belong to the same dry body.
A shallow basin can remain under the generic open-concavity
description. Local-capacity names use the current ratios and graph-step
thresholds described in the [method chapter](../../docs/content/dfnd/classification.md#morphological-refinement).
Those metrics remain inspectable alongside the physical measurements.

The [matched roof control](../../docs/content/benchlab/synthetic/partly_covered_groove/index.md)
keeps one physical opening, adds a mandatory detour and raises the
native buriedness. At the checked station the detour remains
available whenever the probe fits. Use that case to test which
observations warrant a refinement and where a local covered stretch
belongs in the parent characterization.

The [matched curved cuts](../../docs/content/benchlab/synthetic/curved_groove/local_sections.md)
hold the upper opening and horizontal course fixed while changing
physical depth. The local width uses opposing wall hits along
normals derived from each supplied segment. The deep variant
retains the same distributed upper access despite a larger
depth-to-width ratio. Its compatibility `Pocket` label uses
occlusion above one, and the exact fit and escape limits coincide
at its three tested lower stations. Keep the measured support with
each descriptor when reviewing a more specific public name.

The [aperture-derived frame](../../docs/content/benchlab/synthetic/curved_groove/inferred_frame.md)
reproduces the depth contrast without a supplied course. The
[follow-up](../../docs/content/benchlab/synthetic/curved_groove/opposing_walls.md)
uses width at half depth, local signed wall projections and a continuous
chord certificate on a matched trench. The deep bent cut has a trapping
interval at a separate interlayer position. This coexists with distributed
upper access at the starting radius and equal fit and escape at the
three lower stations. Preserve wall shape, depth, coverage and the extent
of trapping as separate measurements in the review under
[#178](https://git.uibcdf.org/MolI/topomt/issues/178).

#### Evidence for the catalogue review

The [paired lattices](paired_lattice_route_coverage_results.md) both have
49 physical openings at 0.4 Å. At the 0.8 Å window scale their chosen
through-routes have about 1 Å of confined entrance followed by nearly
13 Å with lateral escape. The original catalogue reports one
`Percolating` and one `Channel`. Keep the short entrance as local
evidence, with its terminal patches and measured transition interval.
Extrapolating it to either whole lattice would require coverage of the
rest of the finite support.

The [route controls](route_window_coverage_results.md) give a confined
20.489 Å narrow tube, a 9 Å groove with continuous lateral escape and a
four-arm crossing with both kinds of interval. A probe diameter is an
explicit starting scale for the assessment. State the extent that was
checked, confirm that both terminal portions have the intended role
and retain unresolved intervals. The exactly tangent window in the
complete lattice tests whether a method mistakes a single closed
section for a finite band of confinement.

**Proposal for [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**
Use the existing family and IDs for the whole support and describe
local confinement and escape by route, window scale and interval.
Reserve any whole-feature promotion for a supported rule that covers
the claimed extent and handles distinct routes. Keep physical
openings accessible from either parent. Show the relevant original
patches, since an opening can serve a terminal and lateral role.
Use [layer passage](public_layer_passage.md) as an evaluation of
chosen cuts in a depression. A wall saddle becomes a localized motif
when its location and wall support are established.

## 6. Faces and constrictions

### 6.1 Coast, shore and beach

For strict results follow the [three descriptions](strict_contact_contract.md).
The positive-area option records shores. The strict beach is the part
reached by a probe body from a specified incident region. Its area and
the swept volume behind it remain measurement targets.

For local-capacity results, coast characterizes mixed face permeability on a carrier. Shore and beach label nonpermeable and permeable wet–bank face incidences. A constriction in probe space and a solid septum can be near one another. Identifying one does not supply the support of the other.

### 6.2 Past-beach contact

A permeable incidence on a nonresident neighbor can supply local lining and volume descriptors. Their assumptions, units and reach beyond the boundary must be explicit. Consult [dry topography](../../docs/content/dfnd/dry_topography.md), the [metrics contract](metrics_contract.md) and the [native interface analysis](interfaces.md) before interpreting these descriptors as physical geometry.

The [archived decision](../design_archive/dfnd/taxonomy_architecture_decision.md) retains the original reasoning, probes, thresholds, migration stages, and design alternatives. Current runtime extensions follow the [implementation gates](../topography_implementation_route.md).
