# Scientific attribution

Runtime adoption is owned by [#157](https://github.com/uibcdf/topomt/issues/157).
Read the registered [Ackredit consumer guide](../ACKREDIT_GUIDE.md) before
changing these boundaries. The guide's publication is distinct from integration,
and source integration is distinct from installed/public qualification in
[#16](https://github.com/uibcdf/topomt/issues/16).

## User contract

Each reached, successfully completed scientific operation contributes to the
application's current Ackredit session. TopoMT creates bounded captures and
scopes, never an isolated session, import hook, DOI lookup or journal. Completed
empty analyses retain their references. A failed operation earns no completion
credit; genuinely completed child operations remain credited.

`topomt.get_attribution(result)` returns a detached
`topomt.scientific_attribution@1` dictionary. `Topography`, geometric meshes,
`DFNDData`, `ProviderRun` and `ProviderOutput` expose `.attribution` as well.
Raw DFND dictionaries have a separate `scientific_attribution` key; scientific
`raw`, `wet` and `dry` contents retain their definitions. Scalar, tuple and array
helper return types are preserved: use an application-owned Ackredit capture
when keeping the bibliography of a standalone helper result. Copying arrays,
selecting records, inspecting metadata and rendering references earn no new
calculation credit.

The host envelope retains producer/version, explicit bibliographic declarations
with target/roles/context, recording status and an optional portable Ackredit
snapshot. `recorded` means this boundary's recording succeeded; it does not prove
all transitive software is instrumented. `unavailable` retains host declarations
without a recorder. `failed` retains those declarations, any partial provider
snapshot and a catalog-backed `AttributionTrackingWarning`. Warning promotion
does not replace completed science. Unknown legacy attribution is `None`, never
an invented reference to the currently installed producer.

`topomt.cite(result, format='bibtex')` delegates validation/rendering to Ackredit.
It does not register another use. Host declarations remain renderable after an
absent/failed recorder, without changing the original recording status. The
portable snapshot can also include completed contributions from other already
instrumented libraries reached within the capture. Engine internals running in
subprocesses/services are not inferred from imports or automatically observed.

## Method and route inventory

| Boundary | Admission and references | Completion point |
| --- | --- | --- |
| Original fpocket CLI/wrapper | fpocket article and executed original software; adapter-recorded executable fingerprint, unknown version stays unknown | Original files parsed and source-bound Topography accepted in `fpocket/cli.py` |
| Original Pocketeer | Pocketeer software and upstream-requested fpocket article; recorded original version | `pocketeer/library.py` returns accepted Topography |
| Original AlphaSpace2 | AlphaSpace2 software and article; original distribution version | `alphaspace2/library.py` returns accepted Topography |
| Original pyCASTA | pyCAST software/article and CAST construction criterion; original recorded identity | `pycasta/library.py` returns accepted Topography |
| CASTp3 / CASTpFold services | Selected service software/article and CAST criterion, without substituting one service's paper for the other | Selected server adapter obtains and accepts its output; a submission receipt alone is insufficient |
| Original pyKVFinder, GHECOM, CAVER, P2Rank, MOLE, MoloVol, HOLE, POVME, PISA | Selected software/articles and adapter-recorded identity/version; MoloVol/HOLE conditionally credit recognized input data; POVME's compatibility fork retains its own version/URL | Shared `_execution.get_output` returns parsed, validated ProviderOutput; `files` bypasses tracking |
| Native fpocket / TopoMT variant | fpocket scientific criterion and reference implementation; executed TopoMT software | Both direct implementations and their Topography wrappers |
| Native Pocketeer, AlphaSpace2, pyCASTA, CASTp and CASTp3 | Selected method/criterion and reference implementation; executed TopoMT | Direct native functions, wrappers and main dispatcher helpers |
| DFND | Executed TopoMT and actual numerical/geometry children; no invented DFND publication | `dfnd`, `dfnd_to_topography`, direct network queries and derived-data queries |
| Delaunay / regular triangulation | TopoMT construction; Qhull and SciPy only when actually called | Mesh constructor and successful tessellation backend; the weighted four-point shortcut does not cite a fresh Qhull execution |
| Cached mesh use | Original construction records/versions, roles `reused_result` | Successful query using that mesh; no claim of rebuilding it |
| Fixed probe center on a strict DFN | DFND point location and the recorded construction of its existing mesh | The internal point query returns fit and access. Its detached attribution records reused Qhull geometry when applicable. |
| BenchLab bounds on atomic radii | Point location on each of the two endpoint DFNs | Each endpoint retains its own point-query attribution. The bound follows from inclusion of the two free sets. |
| BenchLab probe-radius tree | Strict DFND and the geometry reused at each probe | Each cut keeps its query attribution and the point-query records for named witnesses. The interval links follow containment of finite regions and hull openings. |
| BenchLab spatial volume measurements | Strict DFND branch membership, the existing mesh and TopoMT's analytic volume integration | The shell and unequal-neck studies carry the calculation bibliography into the saved measurements. Reading intervals, choosing a plotted entrance and subtracting previously measured volumes give no fresh execution credit. |
| BenchLab local-exit and wall measurements | Strict DFND component and opening ownership, including the mesh used for each query | The completed profile retains its scientific bibliography. The notebook reads the saved profile, and the independent wall-cover and prism proofs do not invoke DFND. |
| BenchLab junction measurements | Strict DFND regions, face patches, seams and openings | Each completed case records its query attribution. The all-atom reference checks and the notebook reading the saved hop counts are separate operations. |
| BenchLab junction first-exit study | Saved strict DFND graph and recorded source bibliography | The offline walk result retains the original `input_attribution` and graph digest. Replaying the walk and rendering the stored probabilities reuse that geometry. |
| BenchLab chamber branch walks | Strict DFND at two radii and a SciPy sparse cross-check of the rational first-passage solution | Each completed observation retains its geometry keys and scientific attribution. The notebook checks the saved equations without rebuilding the mesh or simulating trajectories. |
| BenchLab shelf-to-core study | Strict DFND for original regions and path incidence, NumPy for the conditional paths and SciPy for the independent finite-difference strip | Keep the source capture and reached analysis attribution. Reading the saved results reuses their bibliography. |
| BenchLab tube clock | SciPy for the Cartesian and strict DFN solves, with original geometric support and capture attribution on the clocks | The independent lattice solve has no DFN parent. Compare retained scientific records without assigning a new execution to a reader. |
| BenchLab finite entry bands | SciPy for local first-departure laws, NumPy for the composed transport model, and strict DFND for landmark ownership | Retain the original landmark capture and the completed numerical analysis separately from the saved whole-tube reference. |
| BenchLab graph boundaries and moving throat | NetworkX maximum flow and SciPy sparse checks of harmonic potentials, with input DFND attribution stored separately | Reused branch graphs carry their saved sources. Fresh tube queries keep their result keys and attribution. The exploratory whole-span constraint invokes only the flow solver. Notebook replay uses the stored fields and independent checks. |
| BenchLab adaptive probe selection | Strict DFND initial construction and repeated queries on one mesh | The completed tube study retains the combined attribution and the individual graph result keys. The notebook replays the decisions from stored mouth supports using the Python standard library. |
| BenchLab two-mouth side arms | Strict DFND for the native graph and NetworkX for biconnected components on that graph | Each stored run retains the native source bibliography and the record of its completed through-route calculation. The notebook reads the saved runs. |
| BenchLab bottom-up sweep | Previously computed strict DFND region graph, with its original result key and bibliography | The offline grouping uses Python and the existing depth cuts. Each case retains `input_attribution`. Side-arm comparisons also retain the source NetworkX through-route attribution. The figure reads the stored levels. |
| Public DFN component analysis | TopoMT for graph groups, walk sampling and supplied weights. NumPy and SciPy for the reached first-exit solve. Pressé et al. (2013) for two-exit maximum caliber. | The captured graph retains its separate `source_attribution`. Selecting a component and reading a saved result add no new analysis credit. [Contracts and evidence](pending_proposals/dfn_component_analysis_api.md) |
| [Public depth motifs](../tests/test_feature_depth_motifs.py) | TopoMT for the bottom-up tree, joining passes and selected depth cut on a registered parent. | Credit `component_analysis` on completion, with the original capture retained as `source_attribution`. Reading the recorded motifs earns no additional credit. |
| [Public capacity motifs](../tests/test_feature_capacity_motifs.py) | TopoMT for strict reprobes, point location, spatial lineage and finite join witnesses on a registered parent. | Preserve the original capture in `source_attribution`, the reached calculations on each sample and the completed `component_analysis` credit. |
| [Public surface passes](../tests/test_feature_surface_passes.py) | TopoMT for exact wall charts, wall patches and ball-layer separation, and NetworkX for the reached joining-route blocks on the chart. | Keep capture credit in `source_attribution`. Credit `component_analysis` on completion and NetworkX on the chart branch that reaches it. |
| [Public section exits](../tests/test_feature_section_exits.py) | TopoMT for the finite ray and opening evaluation. | Credit `component_analysis` for the reached evaluation. The original capture stays in `source_attribution`. |
| [Connected section access](../tests/test_feature_section_access.py) | TopoMT for the clipped power cells, connected free pieces and original hull witnesses. | Credit `component_analysis` for the evaluation and preserve the original capture in `source_attribution`. |
| [Connected slab boundary](../tests/test_feature_slab_boundary.py) | TopoMT for bounded spherical wall integration and clipped structural shores. | The boundary request shares the reached `component_analysis` attribution of its connected section evaluation and preserves the capture in `source_attribution`. |
| [Connected route access](../tests/test_feature_route_access.py) | TopoMT for strict route clearance and connected slab evaluations. | One public call credits `component_analysis` and preserves the original feature capture in `source_attribution`. Invalid argument digestion precedes the calculation. |
| [Finite layer passage](../tests/test_feature_layer_passage.py) | TopoMT for exact sections, separator chords and clipped finite connectivity. | Credit `component_analysis` once per evaluation and preserve the original capture in `source_attribution`. Intermediate partitions and graph routes add no credits. |
| [Separator wall events](../tests/test_feature_wall_events.py) | TopoMT for algebraic wall contacts and strict sectional incidence. | Credit `component_analysis` once per evaluation and preserve the capture in `source_attribution`. Individual contacts and sample bands share this boundary. |
| [Wall separator inference](../tests/test_feature_wall_separator_inference.py) | TopoMT for exact separator proposal, sectional gap tests and limiting-wall evidence. | The completed inference credits `component_analysis` once and keeps the capture in `source_attribution`. Wall area measurement, event sweeps and motif readback share that boundary. |
| [Axial capacity geometry](../tests/test_feature_axial_capacity.py) | TopoMT for the transverse coverage proof, capacity bounds, route witnesses and checked core support. | The completed inference credits `component_analysis` and preserves the capture in `source_attribution`. Reprobes retain their actual DFND calculation attribution. |
| [Axial chamber measurements](../tests/test_feature_axial_chambers.py) | TopoMT for the reached strict section partition, clipped volumes and interior portal area on the certified axial support. | The optional section has its own reached `component_analysis` calculation within the axial query. Reading the motif and its original mouth adds no calculation credit. |
| [Experimental T-Rux mesh](../tests/test_dfnd_trux_provider.py) | T-Rux software, loaded native version and binary identity, after a checked mesh handoff. | The DFND capture and reprobes retain the mesh attribution. SciPy used by other DFND operations keeps its own role. |
| [Face contacts](../tests/test_feature_face_contacts.py) | TopoMT component analysis for reconstructing the common polygons and associating captured crossings. | Both contact readers preserve the original query in `source_attribution`. Only the completed reconstruction earns analysis credit. |
| [Opening areas](../tests/test_feature_opening_areas.py) | TopoMT component analysis for integrating the free hull patches of a strict wet parent. | A completed measurement preserves `source_attribution` and credits the analysis once across the parent, openings and patches. |
| [Wall and atomic contact areas](../tests/test_feature_wall_areas.py) | TopoMT component analysis for integrating the spherical wall and mapping its patches to the original atoms. | Preserve `source_attribution`. Credit `component_analysis` once on completion, including both surfaces and all site and region records. |
| [Wall composition](../tests/test_wall_profile.py) | The profile keeps its completed wall measurement. Each successful label reduction credits `component_analysis`, including an entirely unlabelled wall. | Keep `source_attribution` and `wall_attribution` alongside the reduction. Reading a saved profile earns no credit. The [example](../docs/content/dfnd/examples/wall_sites.py) retains MolSysMT's separate site assignment with its own state, method, software and attribution. Arbitrary labels cannot establish which software ran. |
| [Hydrophobic composition](../tests/test_wall_chemistry.py) | MolSysMT recognizes the sites once at explicit capture. TopoMT verifies the binding and reduces measured contributions. | Preserve the original assignment in `sites`, including its attribution. Each completed reduction credits `component_analysis`. Historical use never repeats recognition. |
| [BenchLab group polarity](../devtools/tests/test_mapped_wall_polarity.py) | A complete nonempty lookup credits MolSysMT and the one requested table, [Grantham](https://pubmed.ncbi.nlm.nih.gov/4843792/) or [Zimmerman et al.](https://pubmed.ncbi.nlm.nih.gov/5700434/). The records were checked against PubMed on 26 December 2026. | Keep the composition and wall records separately. A skipped or malformed lookup earns no scale credit. A saved read retains the calculation's original reference and version. |
| [BenchLab pose reach](../devtools/tests/test_pose_reach.py) | One completed geometry calculation for either an individual pose or a batch on the same captured parents. | Each pose retains its own balance, bounds and uncertainty. Shared candidate preparation and [joint intersection bounds](DFND/pose_reach_mixed.md) stay within that calculation. |
| [Public pose reach](../tests/test_pose_reach.py) | One `component_analysis` on completion of `evaluate_pose_reach`, including a bounded calculation that misses its requested tolerance. | Preserve the detection in `source_attribution`. Probe witnesses, clash integrals, joint proofs and saved readback add no separate uses. |
| [Connected wall patches](../tests/test_feature_wall_patches.py) and [pose evaluation](../tests/test_feature_pose.py) | TopoMT identifies exposed seams, contact pairs and optional whole-carrier or [clipped chamber](../tests/test_chamber_pose.py) occupancy. | Each completed direct request credits `component_analysis` once and preserves `source_attribution`. Internal area and volume integrals share the request's credit. |
| [Prepared pose evaluator](../tests/test_feature_pose_evaluator.py) | Preparation retains the original wall and optional empty-volume bounds. Each pose requires a new evaluation. | Preparation and each completed evaluation credit `component_analysis` separately. `reference_attribution` keeps the preparation record even on a saved read with Ackredit unavailable. Direct calls leave that field empty. |
| [Atom roles and limiting contacts](../tests/test_feature_atom_contacts.py) | TopoMT component analysis for support, dimension, areas and representative tangencies in one wet parent or [registered axial chamber](../tests/test_chamber_atom_contacts.py). | Credit `component_analysis` once per completed request. The shared wall integral and chamber clipping add no second credit. Preserve `source_attribution` separately. |
| [Feature center volume](../tests/test_feature_center_volume.py) | TopoMT component analysis for integrating the selected parent's strict regions by power-cell edge flux. | Preserve query credit in `source_attribution`. Record `component_analysis` once on completed evaluation, independently of graph backend. Reference checks run only during validation. |
| [Axial throat](../tests/test_feature_axial_throat.py) | TopoMT for locating opening endpoints on the captured mesh and evaluating all-atom clearance along the proposed chord. | Keep detection in `source_attribution`. A completed query records `component_analysis` and retains the reached point-location attribution. |
| [Route clearance](../tests/test_feature_route_clearance.py) | TopoMT for locating supplied vertices in the captured mesh and bounding all-atom clearance along each segment. | Keep the original detection in `source_attribution`. A completed query credits `component_analysis` and retains reached vertex location. |
| [Route profile](../tests/test_route_profile.py) | A completed traversal query and each completed length reduction credit `component_analysis`. | The profile retains the independent clearance result. Reductions retain `route_attribution` and the selected source indices. [Captured sites](../devtools/tests/test_residue_route.py) retain MolSysMT's original credit. Reading the saved profile earns no new credit and verifying the current source does not repeat site recognition. |
| [Junction candidates](../tests/test_feature_junction_candidates.py) | TopoMT for counting terminal hops and retaining incidence-compatible bands. | Credit the completed component analysis, preserving capture credit and the original strict support. |
| [Physical junction evaluation](../tests/test_feature_junction_evaluation.py) | TopoMT for arranging supplied cuts, checking arm incidence and bounding the volume of competing extents. | Credit the completed component analysis and retain the original capture separately. A parent without eligible captured support earns no new analysis credit. |
| [Inferred channel motifs](../tests/test_feature_channel_motifs.py) | TopoMT for section moments, fitting and route selection, and checking physical cut incidence. | Credit the completed component analysis on the captured Channel. Preserve its source attribution and any reached DFND point queries. A registry without strict support adds no analysis credit. |
| [Physical section partition](../tests/test_feature_section_partition.py) | TopoMT for clipping the full finite support, keeping other planar connections and optionally integrating the chosen patch area or wet-region volume fractions. | Credit the completed analysis, preserving the source capture and the reached station and witness locations. |
| [Joint physical section partition](../tests/test_feature_joint_partition.py) | TopoMT for arranging planes, removing selected free patches together and optionally integrating bounded fractions. | Credit the completed analysis and preserve source capture identity, input stations and fragment witnesses. |
| [Fixed-position probe access](../tests/test_probe_access_profile.py) | DFND for strict location and new queries. TopoMT component analysis for the completed profile and its bounds. | Keep the source of the capture and every sample. Credit `component_analysis` once on completion. Probe changes reuse the mesh. |
| [Center-volume balance](../tests/test_center_volume_balance.py) | TopoMT component analysis for the whole strict hull at one radius. | Credit `component_analysis` once on completion, including verified empty results. Preserve the original query in `source_attribution`. |
| [Local beach existence](../tests/test_feature_local_beaches.py) | TopoMT component analysis for strict probe-body reach by incident region and polygon. | Credit `component_analysis` once per completed request, including an empty shore table or unresolved decision. Preserve `source_attribution`. Reading the underlying geometry adds no second credit. |
| [Registered wet-wall contact](../tests/test_wet_wall_contacts.py) | Reuse the local beach result for the selected incident region and certify a disk on the same shore. | Preserve the reached analysis and original capture in the relation. Repeated registration and saved readback reuse this evidence. |
| [Component shore reach](../tests/test_feature_shore_reach.py) | TopoMT component analysis for placements across carriers and shared patches on each shore. | Credit `component_analysis` once on completion. Retain `source_attribution`. Local decisions, remote search and overlap tests share that request. |
| [Area on one shore](../tests/test_feature_shore_areas.py) | TopoMT component analysis for coverage, union and overlap on one incident polygon. | Credit `component_analysis` once for the completed measurement including an unresolved interval. Keep `source_attribution`. Internal reach tests and subdivisions add no credits. |
| [Area across all incident shores](../tests/test_feature_shore_coverage.py) | TopoMT component analysis of one parent's shore area, coverage and exclusive patches. | Credit `component_analysis` once per completed query, including empty support. Keep detection attribution. Individual polygons and refinements add no credits. |
| [Sweep in one dry cell](../tests/test_feature_dry_sweep.py) | TopoMT component analysis for the volume union and incident shore breakdowns. | Credit `component_analysis` once on completion, including an empty shore list or a missed width. Retain the captured source attribution independently of the measurement. |
| [Past-beach volume](../tests/test_feature_past_beach_volume.py) | TopoMT component analysis of one finite parent's reach in the entire dry mesh. | Credit `component_analysis` once per completed query. Preserve the detection attribution. Individual cells and refinements add no credits. |
| [Full probe-body sweep](../tests/test_swept_volume.py) | TopoMT component analysis of a selected union, shared and exclusive volumes. | Credit `component_analysis` once on completion regardless of owner count or missed widths. Preserve the original detection attribution. |
| [Optional centroid](../tests/test_feature_centroid.py) | The same component analysis includes first moments, location and the free witness when requested. | Preserve the volume query's single completion boundary. Point location reuses captured geometry without recording another detector run. |
| Public DFND channel mouth profile | Reused DFND geometry and executed SciPy sparse factorization | Calling `Topography.get_channel_mouth_profile` computes a fresh equal-crossing first-exit field. The result retains its attribution envelope. Reading the returned values performs no new scientific calculation. |
| [Finite passage](DFND/boundary_passage.md) | TopoMT component analysis on a captured strict DFN | The public query and [BenchLab reader](../devtools/benchlab/boundary_passage.py) each credit `component_analysis` once when complete. Both keep geometry attribution separately and use the same owner intersection. The [lattice run](DFND/notebook_laboratory_checkpoint.md) records the combined calculations. Reading the saved patch incidences executes no detector. |
| [Point passage](DFND/point_passage.md) | Native DFND location and component analysis | Locate both positions on the captured result and credit `component_analysis` at completion, including virtual cuts. Keep the source attribution separate. The independent distance check with SciPy runs only in tests. |
| [Projected interface admission](DFND/relief_and_interface_admission.md) | TopoMT component analysis of parallel footprints, explicit unions and their local dry sections | Completed assessments retain optional attribution separately from captured DFND evidence. Declaration, removal and relation readback add no method credit. |
| [Dry relief assessment](DFND/relief_and_interface_admission.md#dry-relief-evidence) | TopoMT component analysis and SciPy/Qhull when reached to propose retained hull planes | The saved assessment retains the bibliography for the geometric measurement. Reading, copying or renaming it adds no method credit. |
| [Directional dry relief discovery](DFND/relief_and_interface_admission.md#directional-candidate-discovery) | TopoMT component analysis and SciPy/Qhull when reached for rim and group references | Attribution belongs to the discovery report. Registering a selected group runs the existing captured assessment. |
| [Dry extent and directional candidate comparison](DFND/relief_and_interface_admission.md#directional-candidate-discovery) and [projected topology and boundaries](DFND/relief_and_interface_admission.md#molecular-participants-and-explicit-admission) | TopoMT component analysis of captured exact polyhedral or planar support | Each completed derived report retains its attribution. Reading existing measures adds no method credit. |
| BenchLab Y equilibrium depth profiles | TopoMT integration of the all-atom model on the saved strict regions | The completed `benchlab` geometry route credits TopoMT's rational and analytic interval integration. The saved profiles carry the original graph credit and both upstream artifact digests. Rendering the notebook reads these results. |
| Binomial volume uncertainty | Clopper–Pearson 1934 criterion, executed TopoMT and actually reached SciPy quantiles | Completed conditional interval only; geometric proofs and quadrature bypass the criterion |
| Numerical kernels | NumPy for native array methods; SciPy and Numba at directly reached calls | Successful Python/backend boundary, once per enclosing meaningful operation rather than scalar iteration |
| Native fpocket SASA | Shrake–Rupley criterion and TopoMT implementation | Native surface descriptor computation |
| fpocket druggability | Schmidtke–Barril 2010 criterion, separately from the 2009 detector | Native score call, or an accepted original run reporting the score; no automatic credit in Pocketeer or other detectors |
| Biotite / MDTraj SASA | Selected software/article and Shrake–Rupley criterion | Actual successful SASA call; input reading alone does not earn the SASA article |
| Native AlphaSpace2 probe scoring | AutoDock Vina criterion; executed TopoMT, no claim of executing Vina | `_get_probe_scores` |
| Sphere-union marching cubes | scikit-image and Lewiner method | Actual `marching_cubes` call; an empty input does not credit that backend |
| Optional nearest-neighbor thickness | scikit-learn software/article | Successful neighbor query; explicit neighbor pairs bypass this credit |
| Channel skeleton / experimental graph work | NetworkX software/article when a graph is built; Dijkstra/Brandes only at their reached calculations | Successful graph/path/centrality boundary; experimental scientific status is unchanged |
| Other public geometry/feature helpers | TopoMT and directly used numerical software | Standalone meaningful helper; trivial storage copies and elementary triangle/tetrahedron formulas add no independent literature claim |
| Feature extent reference | TopoMT's comparison of supplied spatial measures | A completed comparison earns geometry credit. Constructing a reference or reading the output earns none. The BenchLab gate studies retain the native depth and all-atom integration scope separately. |

Native inspiration/adaptation is not execution of upstream software. Do not add
all catalogue candidates to a workflow bibliography: Zeo++, for example, remains
a study candidate, not an executed TopoMT integration. General Monte Carlo or
quadrature code does not by itself justify citing a particular unrelated
Monte Carlo algorithm. Method claims must follow the inspected implementation.

## Persistence and compatibility

The [specialist checkpoint](specialist_provider_checkpoint.md) records HOLE's
original 1993 citation request and conditional recognized-AMBER 1984 input-data
reference, POVME's requested 2011/2014 papers and executed compatibility-fork
identity, and PISA's 2007/2026 descriptions. Crossref/publisher metadata checked
on 2026-11-11 supplies complete author lists and issue/page identities; the
original HOLE table's page ending is not copied into the corrected bibliography.
Custom HOLE radii earn no invented AMBER reference. Failed original calculations
retain attempted executable/interpreter identity, controls and diagnostics, but
earn no completed-provider reference. Optional failure/absence and fresh engine-
and recorder-free reading have separate controls. The original POVME empty-ROI
failure remains needs_review under #195, not a scientific correction by #193.

MoloVol's [source overview](molovol/overview.md) records verified bibliography,
original element-resource identity and conditional `input_data_reference`
roles. The neutral route credits selected non-overridden Alvarez radii and
referenced natural-element atomic weights from the recognized resource.
All-radii overrides omit the unused radii paper; custom tables retain their
identity without invented citations. An ionic route has not been admitted and
earns no Shannon citation. Original source/table choices remain recoverable.

An attributed `ProviderRun.save` writes a version-2 ZIP envelope around the exact
version-1 scientific manifest plus detached attribution and its SHA-256. The
original run ID, artifact bytes, field provenance and scientific metadata remain
unchanged. Attribution changes do not define another scientific calculation.
Readers validate both planes. These are integrity checks, not authentication of
who actually produced the declarations.

Unattributed runs still write the original version-1 format. New readers accept
both. Older TopoMT readers accepting only version 1 cannot read the new envelope;
do not claim backward readability by those readers. Source-bound reconstruction
preserves the saved attribution without running a provider or registering
another calculation. Raw historical engine files without saved attribution
remain unrecorded; original source metadata alone cannot establish the version
of TopoMT that historically produced them.

## Bibliography and maintenance

`topomt/_bibliography.py` contains offline publication records, complete author
lists and original-work URLs. The initial review checked original articles and
upstream citation requests, then DOI-registered Crossref metadata on 2026-11-08.
Prefer print-issue years when present (GHECOM and Vina are 2010 despite 2009
online-first dates). NetworkX and scikit-learn use their original proceedings/
JMLR records; do not substitute an expanded later preprint author list.
Pocketeer's explicit citation request was consulted in the clean source at
`d5fc4665923fc4c09c47ac3eb7a6a79ec2fe6bcb`.
The fpocket detector and additional druggability citation requests were checked
in `doc/INTRODUCTION.md` at clean source
`4bb0d8447f62fee77e2c3c29f54b5fcaf5e2c066`. The current coefficients may differ
from the original paper; citation acknowledges the criterion and reference
implementation, not coefficient or predictive-performance equivalence.

The method map and software locators in `_ackredit.py` define roles, not a claim
that an arbitrary import executed its full algorithm. Original software versions
come from the accepted run, never the reader's installed distribution. Direct
in-process numerical backends use the observed installed distribution version.
Unreported versions remain null and original fingerprints remain in context.
TopoMT has no released DFND article/DOI to declare; use its software record and
the actual children until a reviewed publication exists.

For every new/changed scientific route:

1. Identify citable methods, adapted implementation/data and executed software;
   verify original bibliography and any upstream acknowledgement instructions.
2. Add offline declarations and the actual completion boundary. Keep optional
   imports deferred and application sessions intact. Cover direct public routes,
   aliases and evaluated-empty results.
3. Preserve detached result references and original versions, including cached
   reuse and saved reading. Do not add citation keys inside scientific descriptor
   mappings or change scalar/tuple APIs to carry metadata.
4. Test using real Ackredit: selected/unselected branches, reused references,
   nested workflows, absence, failures, strict warnings, import laziness,
   persisted reading and mutation independence. Protocol fixtures do not prove
   original-engine scientific accuracy or installed-tool qualification.
5. Update this inventory and user examples. Link an owning issue for any remaining
   gap; do not close broad attribution work after implementing only one provider.

The public portable contract used here starts at Ackredit 0.9.0. This source
development was received with editable Ackredit `0.12.1+10.g4beb850` at clean
source `4beb850c8ba814e6103b4d303128a1a36eb57610`, Python 3.14.10. That evidence
does not qualify every older provider, Python minor, optional engine, wheel or
Conda package. Broader adoption remains under #56 and delivery/support under #16.

## Volume precision criterion — 2026-11-10

The Clopper–Pearson record was checked against the original 1934 paper
([original-paper copy](https://www.barestatistics.nl/uploads/1/1/7/9/11797954/clopper__pearson_1934.pdf))
and [SciPy's primary API reference](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats._result_classes.BinomTestResult.proportion_ci.html).
Offline DOI/title/authors/year/volume/pages identify that interval criterion.
`binomial_interval` credits it only after successful numerical bounds, plus
actually used SciPy. Fixed-order/refined quadrature and geometric full/empty
proofs earn no binomial citation. Structured public measurements retain their
own detached envelope and reused construction references; legacy scalar/tuple
returns preserve the application-owned capture contract.

## Independent developer reference validator — 2026-11-15 UTC

The standalone checker under `devtools/reference_validator` retains exact
Models, proofs and source identities outside TopoMT's supported scientific
client API. Its rational geometry and cap/wedge control execute no external
detector or numerical backend. The method derivations state their mathematical
trusted base; no DFND publication or original SBL execution is invented.
Public scientific-client attribution and API admission remain the explicitly
owned P6 work under [#76](pending_proposals/dfnd_reference_validation_panel.md),
coordinated with #157, rather than an unqualified production boundary.

The matched-native comparison separately retains the real public DFND result's
`topomt.get_attribution` envelope at its actual completion. Reading/checking
that retained result adds no new native calculation credit. The independent
checker remains runnable without Ackredit or the scientific Python stack.
