# Pending TopoMT Proposals

This directory holds open, issue-backed proposals that may change TopoMT.
Read [the reporting protocol](../reporting_protocol.md) and open the owning
GitHub issue before creating a record from
[`templates/report.md`](../templates/report.md).

## What Belongs Here

Use this directory for proposals concerning TopoMT or `molsysviewer_topomt` that
are not yet accepted contracts or executable backlog items, including:

- new scientific capabilities or algorithms;
- substantial API or object-model changes;
- cross-cutting refactors whose direction is not decided;
- performance strategies that require profiling or dependency decisions;
- exploratory integration designs.

Do not use this directory for:

- confirmed defects: add them to the active code-review backlog or issue tracker;
- accepted architecture: document it in the relevant authoritative `devguide/`
  contract;
- implementation checkpoints: place them with the relevant subsystem;
- broad option catalogs and plans: keep them outside the issue-backed queues
  until split into independently closable themes;
- improvements that belong in a sibling MolSysSuite repository: open the
  owning issue in that repository and follow its reporting protocol.

## Proposal Lifecycle

Every queued proposal has the common front matter, including its owning
`uibcdf/topomt#<number>` issue and an open status. The generated list below
is maintained with `python devtools/devguide_index.py`.

A pending proposal should state the problem, scientific or user value,
alternatives, risks, dependencies, validation plan, and decision questions. It
must not present unmeasured performance claims or speculative implementation
choices as established facts.

After evaluation, record the decision and its guard or normative rule, move
the report to `devguide/archive/`, regenerate indexes, and close the issue.
Archive every resolved, withdrawn, or superseded report; never delete one.

## Open reports

<!-- generated: devguide_index -->

### Active (5)

- [`dfnd_component_count_diagnosis.md`](dfnd_component_count_diagnosis.md) — [#188](https://github.com/uibcdf/topomt/issues/188) — Review the historical dumbbell component-count monotonicity diagnosis. *(active, inspected)*
- [`dfnd_tube_all_atom_receiving.md`](dfnd_tube_all_atom_receiving.md) — [#181](https://github.com/uibcdf/topomt/issues/181) — Reconcile local tube candidates with independently empty all-atom carriers. *(active, measured)*
- [`dfnd_tube_boundary_budget.md`](dfnd_tube_boundary_budget.md) — [#180](https://github.com/uibcdf/topomt/issues/180) — Resolve bounded physical boundary receiving on the frozen straight tubes. *(active, measured)*
- [`review_python_ecosystem_policy_adoption.md`](review_python_ecosystem_policy_adoption.md) — [#56](https://github.com/uibcdf/topomt/issues/56) — Review TopoMT Python ecosystem policy adoption. *(active, measured)*
- [`wide_tube_boundary_numerics.md`](wide_tube_boundary_numerics.md) — [#184](https://github.com/uibcdf/topomt/issues/184) — Resolve wide-tube physical boundary ordering within the numerical margin. *(active, measured)*

### Partial (14)

- [`castp3_terminal_oxygen_policy.md`](castp3_terminal_oxygen_policy.md) — [#84](https://github.com/uibcdf/topomt/issues/84) — Determine terminal-oxygen radius and inclusion policy before extending the empirical CASTp profile. *(partial, measured)*
- [`dfn_component_analysis_api.md`](dfn_component_analysis_api.md) — [#194](https://git.uibcdf.org/MolI/topomt/issues/194) — Standardize depth, passage and path-ensemble measurements on an original strict wet DFN component. *(partial, measured)*
- [`dfnd_anchored_escape.md`](dfnd_anchored_escape.md) — [#178](https://git.uibcdf.org/MolI/topomt/issues/178) — Distinguish local probe fit from the widest route to the exterior on anchored synthetic controls. *(partial, measured)*
- [`dfnd_channel_junctions.md`](dfnd_channel_junctions.md) — [#179](https://git.uibcdf.org/MolI/topomt/issues/179) — Test whether per-opening distances and connected layers can localize channel junctions and their arms. *(partial, measured)*
- [`dfnd_channel_wall_evidence.md`](dfnd_channel_wall_evidence.md) — [#180](https://git.uibcdf.org/MolI/topomt/issues/180) — Evaluate which wall and exposure observations justify native catalogue names on the paired cubic lattices. *(partial, measured)*
- [`dfnd_conformational_msm.md`](dfnd_conformational_msm.md) — [#192](https://git.uibcdf.org/MolI/topomt/issues/192) — Determine which associations between topographic features a conformational state model can recover. *(partial, measured)*
- [`dfnd_dry_tetrahedron_prefilter.md`](dfnd_dry_tetrahedron_prefilter.md) — [#158](https://git.uibcdf.org/MolI/topomt/issues/158) — Test a cheap certificate for skipping dry tetrahedra before constructing the strict DFN. *(partial, measured)*
- [`dfnd_patch_first_passage.md`](dfnd_patch_first_passage.md) — [#183](https://git.uibcdf.org/MolI/topomt/issues/183) — Qualify equal-patch and free-area walks on the strict DFN, including coplanar overlaps, parallel passages and sealed regions. *(partial, measured)*
- [`dfnd_prepared_anchor_queries.md`](dfnd_prepared_anchor_queries.md) — [#199](https://git.uibcdf.org/MolI/topomt/issues/199) — Accelerate repeated exact DFND anchor queries on a prepared result. *(partial, reproduced)*
- [`dfnd_probe_configurational_weights.md`](dfnd_probe_configurational_weights.md) — [#182](https://git.uibcdf.org/MolI/topomt/issues/182) — Bound disjoint probe-center volumes and propagate their uncertainty to chamber weights and entropic free-energy differences. *(partial, measured)*
- [`dfnd_reference_validation_panel.md`](dfnd_reference_validation_panel.md) — [#76](https://github.com/uibcdf/topomt/issues/76) — Reconcile DFND synthetic reference assumptions and freeze independent validation evidence. *(partial, measured)*
- [`noarch_distribution_adoption.md`](noarch_distribution_adoption.md) — [#78](https://github.com/uibcdf/topomt/issues/78) — Adopt the distribution policy and a guarded single-file noarch publication route. *(partial, measured)*
- [`topography_context_and_support.md`](topography_context_and_support.md) — [#60](https://github.com/uibcdf/topomt/issues/60) — Adopt explicit Topography analysis context and spatial support. *(partial, measured)*
- [`track_python_matrix_evidence.md`](track_python_matrix_evidence.md) — [#16](https://github.com/uibcdf/topomt/issues/16) — Track TopoMT Python matrix evidence before a support or release claim. *(partial, measured)*

### Open (27)

- [`annotation_future_import_policy.md`](annotation_future_import_policy.md) — [#57](https://github.com/uibcdf/topomt/issues/57) — Decide TopoMT's future-annotation import rule for Python 3.11–3.13. *(open, inspected)*
- [`castpfold_pending_jobs.md`](castpfold_pending_jobs.md) — [#168](https://github.com/uibcdf/topomt/issues/168) — Resolve the disposition of retained pending CASTpFold synthetic jobs without resubmitting. *(open, inspected)*
- [`caver_tetrahedron_applicability.md`](caver_tetrahedron_applicability.md) — [#155](https://github.com/uibcdf/topomt/issues/155) — Investigate the retained CAVER four-atom failure and supported input scope. *(open, inspected)*
- [`dfnd_2lyz_mouth_comparison.md`](dfnd_2lyz_mouth_comparison.md) — [#190](https://git.uibcdf.org/MolI/topomt/issues/190) — Locate both original 2LYZ mouths and account for their relationship to the strict DFND opening. *(open, inspected)*
- [`dfnd_adaptive_sampling_feedback.md`](dfnd_adaptive_sampling_feedback.md) — [#193](https://git.uibcdf.org/MolI/topomt/issues/193) — Test whether a live DFND access measurement improves adaptive exploration at a fixed budget. *(open, inspected)*
- [`dfnd_comparable_observables.md`](dfnd_comparable_observables.md) — [#188](https://git.uibcdf.org/MolI/topomt/issues/188) — Compare definitions of probe fit, escape and fragment-scale pockets against published methods. *(open, inspected)*
- [`dfnd_fragment_subpocket_accessibility.md`](dfnd_fragment_subpocket_accessibility.md) — [#191](https://git.uibcdf.org/MolI/topomt/issues/191) — Measure the incremental value of DFND access for ranking experimentally occupied fragment subpockets. *(open, inspected)*
- [`dfnd_in_hull_funnel.md`](dfnd_in_hull_funnel.md) — [#184](https://git.uibcdf.org/MolI/topomt/issues/184) — Map which exposed landing patches have continuous near-wall access to a pocket and which admit successful excursions. *(open, inspected)*
- [`dfnd_probe_diffusive_clock.md`](dfnd_probe_diffusive_clock.md) — [#185](https://git.uibcdf.org/MolI/topomt/issues/185) — Determine when a coarse-grained DFN can reproduce independently known diffusion times. *(open, inspected)*
- [`dfnd_probe_maximum_caliber.md`](dfnd_probe_maximum_caliber.md) — [#186](https://git.uibcdf.org/MolI/topomt/issues/186) — Validate a maximum-caliber path reweighting and determine what independent observations can constrain. *(open, inspected)*
- [`dfnd_separated_gates_comparators.md`](dfnd_separated_gates_comparators.md) — [#189](https://git.uibcdf.org/MolI/topomt/issues/189) — Interpret two-gate synthetic outputs on independently located and certified spatial supports. *(open, inspected)*
- [`dfnd_shared_component_edges.md`](dfnd_shared_component_edges.md) — [#181](https://git.uibcdf.org/MolI/topomt/issues/181) — Identify common atom-pair supports of wet components and determine which parts of each edge the probe can reach. *(open, inspected)*
- [`dfnd_time_ordered_gates.md`](dfnd_time_ordered_gates.md) — [#187](https://git.uibcdf.org/MolI/topomt/issues/187) — Qualify continuous probe passage through two gates whose order of opening changes the outcome. *(open, inspected)*
- [`docs_action_runtime_refresh.md`](docs_action_runtime_refresh.md) — [#177](https://github.com/uibcdf/topomt/issues/177) — Refresh deprecated Action runtimes in the documentation workflow at a grouped checkpoint. *(open, inspected)*
- [`dogsite_assessment.md`](dogsite_assessment.md) — [#160](https://github.com/uibcdf/topomt/issues/160) — Assess DoGSite3 service access and pocket/subpocket output semantics. *(open, inspected)*
- [`fpocket_family_review.md`](fpocket_family_review.md) — [#162](https://github.com/uibcdf/topomt/issues/162) — Assess fpocketR, Scipion fpocket and P2C scientific and workflow contributions. *(open, inspected)*
- [`grid_comparison_review.md`](grid_comparison_review.md) — [#158](https://github.com/uibcdf/topomt/issues/158) — Define eligible grid-based comparison questions for pyKVFinder, GHECOM and LIGSITE. *(open, inspected)*
- [`historical_tool_triage.md`](historical_tool_triage.md) — [#163](https://github.com/uibcdf/topomt/issues/163) — Qualify the identity and comparison scope of four historical tool candidates. *(open, inspected)*
- [`interface_reference_review.md`](interface_reference_review.md) — [#165](https://github.com/uibcdf/topomt/issues/165) — Assess PISA and PePrMint interface definitions and comparison eligibility. *(open, inspected)*
- [`mole_tetrahedron_applicability.md`](mole_tetrahedron_applicability.md) — [#156](https://github.com/uibcdf/topomt/issues/156) — Investigate the retained MOLE four-atom complex failure and input scope. *(open, inspected)*
- [`molecular_dataset_review.md`](molecular_dataset_review.md) — [#166](https://github.com/uibcdf/topomt/issues/166) — Qualify PocketPicker and COACH420 dataset provenance before molecular benchmark selection. *(open, inspected)*
- [`native_interface_catalogue_handoff.md`](native_interface_catalogue_handoff.md) — [#197](https://github.com/uibcdf/topomt/issues/197) — Review and hand off a native BindingMT interface catalogue with explicit MolSysMT and TopoMT ownership. *(open, inspected)*
- [`related_application_review.md`](related_application_review.md) — [#164](https://github.com/uibcdf/topomt/issues/164) — Assess topography API and user-workflow lessons from MolModa, Pocket2Mol and SurfDock. *(open, inspected)*
- [`specialist_pore_review.md`](specialist_pore_review.md) — [#161](https://github.com/uibcdf/topomt/issues/161) — Assess HOLE and CHAP as specialized pore-profile comparison references. *(open, inspected)*
- [`topographic_physicochemistry.md`](topographic_physicochemistry.md) — [#198](https://github.com/uibcdf/topomt/issues/198) — Develop explicit physicochemical observations on topographic feature supports, complementary to BindingMT. *(open, inspected)*
- [`volume_reference_review.md`](volume_reference_review.md) — [#159](https://github.com/uibcdf/topomt/issues/159) — Assess POVME, MoloVol and PyVOL as scoped region and volume references. *(open, inspected)*
- [`zeopp_assessment.md`](zeopp_assessment.md) — [#167](https://github.com/uibcdf/topomt/issues/167) — Assess Zeo++ periodic accessibility definitions and source acquisition before comparison. *(open, inspected)*

<!-- /generated -->
