# DFND Research Program — characterization first

Reading update (2026-11-07): this is the intended product/research programme,
not a statement that every capability below is implemented or qualified. Use
the [resumed synthetic laboratory](notebook_laboratory_checkpoint.md) for current
work: characterize one case and its necessary variants, implement the justified
increment, then continue; proteins follow the synthetic phase. The
[theoretical reconstruction](core_theory_review_2026_11_06.md) and
[MOLE comparison](mole_comparison_2026_11_07.md) qualify earlier passage, complete
coverage, dynamic-identity and uniqueness language. In particular, a claimed
absence of external baselines does not establish novelty or physical validity.

The north star is **not** "match other detectors". It is:

> **Give the user a rich, complete, useful characterization of a surface's
> topography — including things no other tool offers.**

An independent geometric reference tests whether DFND answers its own question.
Comparison with another method tests what the two can tell a researcher about
the same location. Experimental fragment positions can then test whether an
access measurement adds information to an existing pocket score.
[Validation plan](validation_plan.md) · [Comparison studies](#comparison-studies)

## 1. What DFND offers the user (the spine)

This is the product: a complete topographic characterization, not a single
pocket-volume number.

- **A complete cavity inventory.** Pockets, voids, channels, percolating
  regions, and their mouths — every concavity of the surface, classified, not
  just the top-ranked druggable pocket.
- **Probe residence and transit.** Two faces of the same tetrahedron can each
  admit the sphere while their free patches belong to disconnected interior
  regions. The strict DFN records which free regions actually meet which
  face patches. [Worked six-atom case](../../docs/content/benchlab/synthetic/separated_gates/index.md)
- **The solid (dry) side.** The dry network, interfaces/coasts, and *sealed
  voids* (no transit path = truly enclosed) — relevant to trapped waters/gases,
  packing defects, and protein–protein interfaces.
- **Rich per-feature shape.** Topological and solvent volume, mouth area, gate
  constriction, buriedness (`face_depth`), internal depth structure
  (`topological_depth` / `depth_regions`), and internal throats/chambers — a
  *shape*, not a scalar.
- **Dynamic characterization.** TopoMT can compare strict DFN results across
  frames and record component splits and merges. For a pair of distant features,
  the research question is whether changes in access through identified gates
  reveal an association beyond pocket-volume changes. Molecular correspondence
  and the strength of the association each need evidence.
  [Dynamic study and controls](dynamic_topology.md#association-between-distant-features)
- **A topological fingerprint.** The whole cavity *network* — pockets + channels
  + voids + their connectivity via dry interfaces — as a comparable descriptor
  for structural comparison, clustering, or ML features. A volume cannot.

Each of these is something a user can inspect, act on, and learn from. None of
them needs an external baseline to be worth offering.

## 2. Where it goes (the ambitious directions)

Framed as characterization the user *gains*, not benchmarks to *win*:

- **Cavity dynamics.** Measure how often two tracked gates open together or
  in opposition in independent MD runs. A conformational MSM can predict the
  association between state means over its validated lag times. Live DFND
  observations can also guide selection of the next replicas in an adaptive
  experiment.
  [Conformational MSM, #192](../pending_proposals/dfnd_conformational_msm.md) · [Adaptive sampling, #193](../pending_proposals/dfnd_adaptive_sampling_feedback.md)
- **Cryptic pockets.** Track openings at fixed probe radius across
  conformations ([#154](https://git.uibcdf.org/MolI/topomt/issues/154)).
  Test [blind site recovery](https://git.uibcdf.org/MolI/topomt/issues/203)
  on synthetic controls first. At molecular case selection,
  [review CryptoBank](https://git.uibcdf.org/MolI/topomt/issues/205)
  for mapped apo/holo observations and alternative apo structures.
  Keep the reference site and bound ligand hidden until scoring.
- **Ligand ingress/egress + tunnel tracking.** Channel + gate + (future)
  navigability = permeation pathways, tracked with stable identity along a
  trajectory.
- **Cavity-topology fingerprint.** From the lineage/identity/registry machinery
  to a comparable network descriptor.

Honest dependencies: the dynamic frontier needs lineage solid at scale and MD
infrastructure; any "a probe of radius *r* passes" statement needs
`validated_probe_path` / `widest_gate_path` (deferred). These gate *specific
claims*, not the value of the characterization itself.

## Comparison studies

Choose the comparison by the quantity a user wants. CASTp supplies pocket
surface and volume measurements. MOLE and CAVER supply routes and constrictions.
fpocket and P2Rank can rank candidate sites. Experimental poses provide an
observed location. Before comparing values, match the support, effective radii
and exterior. A mismatch can reveal a useful difference in what the methods
measure. It can also expose a mistake in DFND.

| Study | What would answer the question? |
| --- | --- |
| [#188 · Closest published counterparts](../pending_proposals/dfnd_comparable_observables.md) | Compare fit, escape and fragment-scale regions with explicit published definitions. Identify a shared capability, a lesson for TopoMT and a control that could distinguish the methods. |
| [#189 · Six atoms and two permeable gates](../pending_proposals/dfnd_separated_gates_comparators.md) | Locate each original result relative to the known passage at 1.0 Å and complete barrier at 1.4 Å. A pocket location and a gate-to-gate path answer separate questions. |
| [#190 · Two mouths in lysozyme](../pending_proposals/dfnd_2lyz_mouth_comparison.md) | In the frozen 2LYZ pilot, map the two OpenCASTp mouths and the single DFND opening. Independently check which passages exist under a shared exterior definition. |
| [#191 · Fragment occupancy within a pocket](../pending_proposals/dfnd_fragment_subpocket_accessibility.md) | On held-out proteins, compare the rank of experimentally occupied subpockets with and without DFND access while keeping volume, detector score and candidates fixed. |
| [#154 · Association between distant gates](dynamic_topology.md#association-between-distant-features) | On two separate chambers, compare access, volume and lining-atom changes under known coupled and independent motions. Use D3Pockets and Pocketron as published comparators. |

The first [anchored fit and escape controls](../pending_proposals/dfnd_anchored_escape.md)
are measured on the shell and split gates. The first [conformational MSM control](../pending_proposals/dfnd_conformational_msm.md#executed-analytic-controls-2026-12-07)
has an analytic answer. Measuring the association between two moving sites
still requires fixed-probe observations on matched frames.
The lysozyme and fragment studies are queued for the molecular phase. A positive,
null or unresolved result belongs with its conditions and evidence in the case
record. [Comparative findings protocol](../comparative_findings.md)

---

*Operational counterpart: [`validation_plan.md`](validation_plan.md). Output
maturity: `output_status.py`. Honest failure log:
[`known_limitations.md`](known_limitations.md).*
