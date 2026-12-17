# From a wet DFND component to a usable topographic feature

**Delivery review and proposed order, 16 December 2026.** Can a researcher
start with a molecular system and a probe, inspect a finding in `Topography`
and tell what occupies that space, how it communicates with the exterior
and which parts of its description are uncertain?

This is the public delivery view of [stages 5 and 6](feature_and_motif_development_plan.md#6-review-and-deliver-each-result).
Keep the [two research counters](notebook_laboratory_checkpoint.md#implementation-progress-for-the-two-plans).
Four of six geometry stages have met their experimental criteria. That
fraction measures work on the underlying methods. The public scope below
needs its own evidence by family. The [spatial itinerary](spatial_characterization_itinerary.md)
supplies individual experiments. The [registry contract](../topography_conceptual_contract.md)
governs identity, measurements and relations.

## How this helps drug design

When two subpockets have similar volumes, what can a researcher learn
from their accessibility and the chemistry of their walls? Use this
question to prioritize the information available from a feature ID.

* **Where is there room?** Report the extent of each subpocket and
  distinguish local fit from access through a specified opening.
* **Which atoms face that space?** Tie [chemical characterization](../pending_proposals/topographic_physicochemistry.md)
  to the stated [atom role](#three-questions-per-atom) and spatial support.
  Show which parts of the wall contribute to a polarity estimate.
* **What does a particular ligand occupy or contact?** Keep the
  [pose evaluation](../topography_conceptual_contract.md#7-contextual-contact-and-occupancy-evaluations)
  separate from what a spherical probe can reach.

Synthetic controls establish the meaning of the measurements. After
that phase, [study #191](../pending_proposals/dfnd_fragment_subpocket_accessibility.md)
will test whether accessibility adds information beyond volume and an
existing detector score when ranking experimentally occupied subpockets.
Report a null result or a loss as well as a gain. An observed fragment
position alone cannot establish its entry route or binding affinity.

## What works today

The [dispatcher](../../topomt/get_topography.py) defaults to `pocketeer`.
Select `method='dfnd'` and explicitly request `connectivity_policy='shared_faces'`
for the strict study. DFND's [query default](../../topomt/dfnd/config.py)
is still `local_capacity`. Record the radius with units, source selection,
frame, radii model, hull and reporting filters. Record the actual backend.
Changing either default requires a separate compatibility decision.

| Layer | Evidence already available | Missing for delivery |
| --- | --- | --- |
| Space for a probe center | Strict local regions, including disconnected parts of a tetrahedron, patches, seams, finite components and hull openings. [Physical controls](strict_contact_contract.md) test against all atoms. | Bound the claim to verified queries. Preserve ties, split ownership, zero clearance and any unresolved reference. Keep trial contact and swept probe volume distinct from center positions. |
| Registered parent and boundary | The [adapter](../../topomt/dfnd/api.py) gives reported parents contextual keys and links eligible mouths in both directions. [Twelve profiles](../../docs/content/benchlab/synthetic/public_projection_audit.md) check the transfer. | Check the full supported family matrix under filtering, units, selection and registry mutation. A suppressed result, a diagnostic family and an inaccessible region are three different outcomes. |
| Reading a finding | [Depth and physical openings](feature_depth_and_sections.md) on a strict parent, [distances and first exits](../../tests/test_channel_mouth_profile.py) for channels. Native [component analysis](../../topomt/dfnd/component_analysis.py) also exposes bottom-up, walks and probability models. | Give each supported question a route from the feature ID, with a definition, cost and unavailable cases. A depth in graph crossings needs its mesh and reference. A walk needs its transition law. |
| Measuring a region | [Native measurements](../../topomt/dfnd/data.py) distinguish carrier, bare empty and expanded-ball exclusion. [Local moments](local_moments.md), wall areas and partial carrier volumes have experimental controls. | Return a quantity with units, support, error or convergence status. Count only the selected connected portion when another piece shares a carrier. Keep center volume, probe sweep and surface area separate. |
| Interpreting a shape | [Four native families](feature_catalog.md), provisional one-opening refinements under local capacity, and registered `Mouth` boundaries. | Qualify strict morphology, spatial extent and the evidence for refining or withholding a name. Preserve compatibility labels until a reviewed decision. |
| Inside one component | [Chambers and throats](object_model.md) have parent-level examples. Spatial studies localize passages and compare candidate partitions. | Distinguish a motif on a parent, a route evaluation, a landmark and a separately registered feature. General region-to-region containment needs a [supported relation](../topography_conceptual_contract.md#6-relations-and-spatial-interfaces). |

One component can support several findings. A parent need not exhaust its
whole component once a subregion is independently delimited. Keep the source
support and the observed feature extent separately recoverable. A count of
openings cannot supply a branch point, and an open patch need not be a
registered `Mouth`.

## How to read one finding at several levels

Keep the [agreed scopes](taxonomy_architecture_decision.md#passage-and-confinement)
and the [three physical descriptions](strict_contact_contract.md#one-model-three-questions).
The scopes answer different questions about one result. Their order below
starts where a reader enters. A finding can have many supports, motifs and
evaluations. Expose a summary first, with a route back to each observation.

| Reader's question | Scope and information to retain |
| --- | --- |
| What did I find? | The registered **topographic feature**, its ID, family, shape, catalogue dimension, maturity, query, source key and relations to other findings. Show eligible `Mouth` children and the number of physical openings separately. |
| Where is it? | Geometric support of the feature or of a specified part. Declare center positions, volume, wall, opening patch, rim, route or landmark. Retain frame, units, probe, uncertainty and how the support can be recovered. |
| What is inside it? | Localized motifs and their incidence. Chambers, arms and branches can occupy regions. A constriction can occupy a band. A position chosen to represent one of them needs its own evidence. Track unassigned and shared support. |
| What can the probe do? | Evaluations at a stated radius or across several. Identify connected destinations, passage, depth, bypass, local confinement and any change of ownership. For directed walks or probabilities also declare the source, sinks and transition law. |
| What forms its boundary? | Exposed openings, wet and dry neighbors, candidate atoms, limiting contacts, wall contributions and molecular identities on the requested support. Retain the different roles below. |
| How was it obtained? | The finite DFND component, local regions, common free patches, mesh and query. Preserve the path from each reported measurement to its native evidence without requiring the user to manipulate a graph. |

These scopes do not imply a chain of registered parents and children.
For instance a route is an evaluation of a channel, a chamber may remain
a motif, and several mouth children may belong to the same parent.

## Recover the coast, shore, beach and past-beach

Always state the query policy. For strict evidence distinguish **which
cells touch**, **where the center can go** and **where the body reaches**.
Fix the finite component, probe radius and mesh before measuring anything.
Select `shared_faces` and `dry_adjacency='positive_area'` for the common
polygon records. Keep other adjacency policies explicit. A line or point
alone has no positive area. Opposite triangles can have different atom
triples and still share a polygon.

| Object | Strict meaning | Current evidence and what to expose |
| --- | --- | --- |
| Wet or dry tetrahedron | Wet when some local region admits the center. A dry tetrahedron admits none. A wet tetrahedron can contain several disconnected regions and excluded space. | Preserve every carrier and its four source atoms. Resolve ownership by local region. Retain isolated full-dimensional dry cells. |
| `sealed`, `coast`, `open` | Respectively zero, one to three, or four original faces with a free patch. Count each face once. A sealed wet cell is possible. A strict dry cell is sealed. | This is a carrier class. Even in an open cell the chosen region may own only some exits. |
| Wet–wet crossing and hull opening | A common free patch connects its owners. A connected free patch on the hull supplies a physical opening. | Retain parallel patches, seams, local owners and the optional public mouth ID. Keep the exterior out of the finite-component traversal. |
| Dry bank and `shore` | Positive-area dry–dry polygons link dry cells. The **whole** common wet–dry polygon is a shore. It blocks center passage. | Native records give polygon and incident regions. Keep both dry depths, one from shores and one from the hull. Adjacency does not establish reach. |
| Local `beach` | The part of the relative interior of a shore swept by the open probe body from one incident wet region. The infimum distance must be strictly less than the probe radius. | BenchLab measures reach per region and shore. Equality alone is insufficient. Distinguish a witnessed subset, certified absence and unresolved extent. |
| Component coverage | Intersect the same shore with the sweep from the **whole** specified component. Other carriers can contribute. | [Remote placements](component_shore_reach.md) add 22 polygons to the 129 reached locally in four queries. Preserve local and remote sources, then take the union once. |
| `past-beach` | The part of the sweep inside the dry union. This is a volume on the declared mesh. | Include every dry target, including those without a shore. [Two passages](passage_sweep.md) have 38 such targets among 100 reached cells. Conversely 33 shore-bearing cells receive zero. Bound overlap before summing. |

The [local-capacity records](../../topomt/dfnd/components.py) also use
`coast_faces` for wet–dry face incidences. They label each incidence
`shore` when impermeable or `beach` when permeable. The [historical proxy](metrics_contract.md#23-solvent-volume-estimate)
`beach_pocket` collects adjacent dry cells, vertices and a volume estimate.
Keep those fields for reproducibility. Never read a strict swept area or
volume from these labels. The strict builder returns before those local
enrichments because a carrier can support more than one component.

## Which boundary atoms belong to this finding?

### Three questions per atom

Use the [three observations already planned](strict_contact_contract.md#which-atoms-line-the-component)
and [tested on small systems](limiting_contacts.md) as the starting point
for the reader. The following terms describe roles. Public field names
and the positive-area convention still need review under #180.

| Proposed term | Question for one wet component at one probe radius |
| --- | --- |
| **Support atoms** | Which atoms are vertices of the tetrahedra supporting this component? |
| **Lining atoms** | Which atoms form the wall of the space available to the probe center? Retain the extent and dimension of each contribution on the expanded sphere. |
| **Contactable atoms** | Which atoms can the spherical probe touch in the limit from this component? Locate the contact on the original atom. |

Use *lining atoms* in reader-facing English, with the feature specified
where useful, as in *atoms lining the pocket*. The term is familiar in
[cavity studies](https://pmc.ncbi.nlm.nih.gov/articles/PMC2582456/) and
[pathway analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC3475669/).
State the selection rule for each method. The positive-area criterion
below is a proposal for strict DFND. Preserve earlier uses of *lining*
with their original definitions. Introduce *contactable atoms* in prose
as *atoms the probe can touch*. A measured contact in a supplied pose
belongs to a separate evaluation.

For a component $C$ and probe radius $p$, the common geometric test is
$x\in\overline C$ and $\lVert x-a_i\rVert=R_i+p$. The limiting center $x$
and the [physical contact point](limiting_contacts.md#definition-and-units)
are different locations for the same tangency. If any such point counts
as a boundary contribution, the last two atom sets coincide. Under the
[positive-area proposal](../pending_proposals/dfnd_channel_wall_evidence.md#proposal-after-checking-the-inner-windows-15-december-2026),
the lining selection includes only patches. Contactable atoms also include
those with only a curve or isolated point. Preserve dimension and area so
either interpretation can be recovered from the same evidence.

Carrier membership is independent of this test. Nor does reaching an atom
from $C$ imply entry from the exterior. A probe placed in a void can have
contactable atoms. Candidate lists and contacts in a particular ligand
pose have separate uses below.

### Evidence and compatibility

Preserve [each role](../topography_conceptual_contract.md#3-spatial-support-and-representation)
independently, keyed by input atom, parent, support, probe and frame.
Roles can overlap. A single list or a sequence of nested selections loses
information. Every role needs an availability state.

| Role | What qualifies an atom | Availability or decision |
| --- | --- | --- |
| Carrier or boundary support | A source vertex of the parent carriers or of an opening's supporting faces. Preserve the ownership of each opening. | Native and registered `atom_indices` have a declared source role. A mouth triangle vertex alone does not prove contact with the physical rim. |
| Candidate behind a face | A vertex in adjacent dry support selected by the local beach rule. | Keep `beach_pocket` and the compatibility union `accessible_atom_indices`. These candidates do not exhaust or certify physical contacts. |
| Limiting contact from this component | A sequence of admissible centers in the chosen support can approach tangency to the atom under all-atom exclusion. A limiting center can touch several atoms. | [Checked experiment](limiting_contacts.md). Distinguish `excluded`, `isolated` (point), `curve` and `patch` by the highest dimension present. Preserve untested or unresolved separately. Strictly free placements have a gap. |
| Wall with positive area | A two-dimensional contact patch on this support. The limiting center lies on the expanded sphere. The physical contact lies on the original atom. | Proposed selection for the physical wall under #180. Keep isolated and curve contacts queryable. For atom radius $R_i$ and probe $p$, scale center-wall area by $(R_i/(R_i+p))^2$ per atom. Keep both areas and their errors. |
| Molecular participant or actual contact | Recover source indices, groups and selections. A particular ligand pose, contact rule and distance policy define a separate contact evaluation. | Aggregate chemistry over an explicit role with stated area or count weights. A dry bank does not identify a molecule. Probe contact cannot imply ligand binding. |

Three checks prevent a misleading wall selection.

1. [Separated gates](limiting_contacts.md#results-on-two-benchlab-inputs) at
   1.4 Å give the same six support atoms to both pockets. Their positive
   wall patches belong to PDB atoms 1, 2, 3, 4 and 1, 2, 5, 6 respectively.
   Assign them by spatial ownership. The two parents must remain distinct.
2. The [opposite dry tip](strict_contact_contract.md#which-atoms-line-the-component)
   can supply positive wall area while the center remains on the wet side.
   The [groove](mesh_sections.md#what-would-a-vertex-list-miss) at 2.2 Å
   has 40 wall atoms. The SciPy wet vertex union misses 22 of them,
   accounting for 23.83% of the wall area.
3. A [curve or point](../../tests/test_limiting_contacts.py) can have
   zero area yet still constrain placement. Test a confirmed gap on one
   side of the threshold and positive area on the other. Reconcile the
   whole wall with the sum over disjoint [bands](wall_sections.md).
   Count a shared atom once when reporting an atom inventory.

## Acceptance by family

Use the same explicit strict query for the reference comparison and public
readback. Preserve the local-capacity output as a separate comparator.
For each row independently record **geometry**, **registration**, **measurement**
and **interpretation**. A correct registry can faithfully reproduce a coarse
name. A provisional interpretation must remain visible as such.

| Finding | Starting controls and current result | What the user still needs |
| --- | --- | --- |
| Enclosed `Void` | Closed shell and the tetrahedron after closure give enclosure. A void has zero physical openings and undefined depth to the exterior. | Recover its own volume, wall, lining atoms and spatial extent. Separate several voids, a void with an island and a toroidal passage. Follow the same interior across closure, splitting and loss of fit. |
| One opening | The opened shell and the open-roof groove can both give `Pocket`. `OpenConcavity`, `Groove` and `Cleft` refinements use local morphology with provisional thresholds. | Compare the shell, narrow well, groove and flask at several probe sizes. Report the opening, trapping interval if established, lateral escape, depth and elongation independently. Losing fit differs from surviving without an exit. Allow indeterminate shape. |
| `Channel` | The straight and bent tubes and the Y recover incident mouths. Mouth profiles measure distances and first-exit probabilities. | Return a route for a stated objective and endpoints, its length, clearance, limiting section, alternatives and verified wall intervals. Distinguish a bend, crossing, paired junction, blind arm, bypass and a chamber with windows. Count arms from supported corridors. |
| `Percolating` and passage in other families | The [two lattices](confinement_and_percolation_review.md) each have 49 openings. One registers `Percolating` with no mouth children and the other `Channel` with 49. | Preserve all physical opening IDs. Ask which specified sides communicate, even within one opening. Separately localize exposed, confined and unresolved stretches of a route. Both passage and confinement can hold. |
| `Mouth` and internal boundaries | Registered mouths of eligible parents have support and reciprocal links. A chamber window, a throat and a hull opening can lie apart. | Recover the connected aperture, owner, area and adjacent wall. Test a split face, several openings on one carrier, closure, and two nearby necks. Give an internal boundary a physical role before deciding whether to register it. |
| Several motifs or findings in one parent | The [dumbbell](../../docs/content/benchlab/synthetic/dumbbell/index.md) and [four-window chamber](../../docs/content/benchlab/synthetic/chamber_with_four_windows/index.md) exercise cores, necks and access. | Locate chambers, subpockets, throats, funnels and junctions with explicit support. Report overlap, unassigned space, uncertainty and alternative partitions. Separate a capacity core from a depth core and a branch region from its representative point. |

Keep [diagnostic families](../../topomt/dfnd/output_status.py) inspectable
at their native level. For this first delivery, distinguish confirmed,
provisional, unsupported and conflicting evidence in the study record.
Do not add new enum values or public types through this plan.

## Recommended order and stopping rules

1. **Trace the public baseline first.** Extend the [existing audit](../../devtools/benchlab/public_projection_audit.py)
   with a small fixed panel drawn from the table. Start with the tetrahedron
   on both sides of closure, closed and opened shells, groove, tube, Y and
   paired lattices. Include separated gates to test atom ownership.
   For each, record the independent expectation, strict
   regions and openings, reported families, parent and child IDs, physical
   opening to optional mouth mapping, support and available measurements.
   Check each assertion from the public object before looking at raw
   records. Reconcile with the native graph afterwards. Use the molecular
   entry point wherever possible and mark adapter-only fixtures. Account
   for every suppressed or unregistered item. First deliverable is a table
   of passes, discrepancies and unavailable fields per actual query.
2. **Make the common measurements trustworthy.** For each parent relate
   spatial support, probe-center volume, mouth and wall area, depth,
   representative positions and contact atoms to their definitions. Test
   split carriers and shared faces, overlapping cuts, an external lining
   atom and alternate units. Check that disjoint portions add to the whole
   within error, that overlapping portions are counted once, and that the
   chosen representative belongs to the claimed free region. Preserve
   unresolved measurements and the dry graph. Follow the [contact contract](strict_contact_contract.md#which-atoms-line-the-component)
   and [registry requirements](../topography_implementation_route.md).
3. **Resolve the one-opening cases and exposure first.** Use the fixed
   observations above to test the [passage hierarchy](taxonomy_architecture_decision.md#passage-and-confinement)
   under #178 and #180. Compare with current names, freeze any proposed rule,
   then test unseen geometries. Keep weak evidence as descriptors. Review
   discrepancies and any promotion change with the maintainer.
4. **Finish internal localization under #179.** Keep the shared-plane Y as
   a regression. Reserve a displaced unequal-arm junction and a matched bend
   before tuning an automatic selector. Withhold the reference location and
   arm directions. Score the location, missed and excess volume, openings
   and false branches separately. Check the chamber, branch and bypass
   alternatives. Retain ambiguity if the data do not distinguish them.
5. **Deliver each accepted result from a feature ID.** For every named
   result decide whether it belongs in a descriptor, motif, evaluation,
   boundary, landmark or independent regional feature. Test parents,
   filtering, rename, removal, copying and stale support. Preserve source
   atoms and units. Show a working reader example without a graph traversal.
   Reuse [component analysis #194](feature_depth_and_sections.md) for
   advanced questions. Any new naming or relation requires the catalogue,
   method documentation, support contract, attribution and tests together.
6. **Run the acceptance panel.** Include simple, ambiguous, near-threshold,
   multi-component and held-out cases. Replay the same strict inputs on
   Python and Rust. Require matching ownership and bounded measurements
   for each advertised capability. Report mismatches, missing evidence and
   runtime and memory separately for detection and optional analysis.
   Keep full reference proofs out of routine detection. Verify the built
   package and examples before claiming general support.

For each family, count a capability as delivered only when a user-facing
query, a reference or justified control, a negative or ambiguous case and
an executable example agree. Report coverage by capability with a frozen
denominator. Avoid extrapolating a percentage from the number of notebooks.
Keep a record of which conclusions would change a scientific decision.

The first target is **static wet geometry**. The lining atoms then support
[chemical characterization](../pending_proposals/topographic_physicochemistry.md)
such as polarity. A molecular interface additionally requires identified
participants. [Probe kinetics and thermodynamics](probe_thermodynamics_and_kinetics.md)
can enrich a supported feature. [Time-dependent tracking](dynamic_topology.md)
is a later study. Protein transfer follows the synthetic phase. None of these
extensions needs to hold up a validated static reading.
