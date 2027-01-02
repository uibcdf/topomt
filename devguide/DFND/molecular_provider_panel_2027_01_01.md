# Molecular provider comparison protocol

The [BenchLab panel](../../docs/content/benchlab/molecular/provider_comparison.md)
extends the earlier matched 1CRN, 2LYZ and 2PK4 work under
[#188](https://git.uibcdf.org/MolI/topomt/issues/188). It adds a comparison
against both archived server routes, the OpenCASTp Python reference and
original fpocket. Track follow-up by observable under #188.

## Corpus and choice of first cases

The [OpenCASTp inventory at `1025ac3`](https://git.uibcdf.org/MolI/opencastp/src/commit/1025ac33a9f2949edae720c3521b9b18028f0bef/devguide/artifacts/server_benchmark_inventory_2026_10_04.json)
identifies the original server artifacts already held by TopoMT. All 95 ZIPs
and their PDB payloads reproduce the inventory hashes. This is 89 PDB IDs and
91 distinct PDB payloads. The two server archives for 1A4J and 1TCD use
different PDB bytes. Matching a protein name or PDB ID alone is insufficient
for admission. The minimal diagnostic runs and 1MRG probe controls belong
to separate representation checks.

## Execution identity

The native capture used TopoMT source `a53d9ae7`, MolSysMT source
`a76597dd3`, SciPy 1.18.1 and NumPy 2.5.5 in `MolI_dev@3.14`.
The stock clipper binary SHA-256 was
`dc1b57e0c4a2e306da4fe993569146166a03a50f06ec97cbeea313eb7e2124a8`.
One worker and one numerical thread ran the five cases serially.
Peak RSS per process was at most 530 MiB. No service submissions
were needed to compare the original server results.

| Cases | Purpose |
| --- | --- |
| 1CRN | Small control with a previously certified void and original Fold output. |
| 1STP | New matched capture with two original server archives and an independent fpocket comparison. |
| 3PTB | New matched capture with insertion codes in the common input to the two original server archives. |
| 2PK4 and 2LYZ | Existing ligand and escape controls. The new panel uses the archived heavy-atom axis. The previous protein-only studies keep their original input and results. |

## Comparison axes

1. Freeze the PDB payload, frame, participants, selection, atom map and probe.
   Record the ordered binary64 coordinate and radius digest. Preserve a
   protein-only or ligand-removed analysis as a separate preparation with its
   own identity.
2. Compare DFND shared-face results with the OpenCASTp `literature` route on
   identical arrays and probe radius. A common tetrahedral carrier gives a
   candidate correspondence. Count one-to-many and many-to-one relations
   without imposing a unique assignment. A pair without a common carrier
   remains spatially unresolved.
3. Read each original CASTp archive in offline files mode. Preserve original
   reported mouth counts and atom labels. Only map original membership to
   DFND candidates after the source-binding check passes. A lining atom and
   a Delaunay support atom retain separate meanings. Compare area and volume
   only when the reported quantities have a common domain and surface
   definition.
4. For fpocket, check the submitted atom axis and record the identity of the
   executable and exported receptor. Retain original ranks and alpha-sphere
   memberships. Register sampled alpha centers at the same coordinates in
   the DFND probe model. Alpha-sphere cluster ranking, local steric fit and
   whole-component escape answer separate questions.
5. Verify selected correspondence points with exact tetrahedral containment
   and clearance against every retained atom with its own radius. On a
   different-mouth-count pair, look for a certified path to a supporting
   hull face and an unobstructed outward ray. Sample the original mouth
   triangles using at most the first three source triplets per mouth and the
   first two available DFND face pieces per triplet. Independently check the
   sampled positions too. These are local certificates and positive paths
   for the received hard-sphere model. General whole-protein enumeration
   and certified complete region volumes remain at the
   [reference-validator checkpoint](reference_validator_checkpoint.md).

## Matched 2PK4 audit under #188

The [follow-up](../../docs/content/benchlab/molecular/2pk4/matched_regions.md)
uses the stock clipper identified above, SciPy/Qhull and the pinned
OpenCASTp Python source at `a5422a58f834b75d61711a02c2b76d03c849e967`.
Run the five preparations serially in separate processes. The
`molecular_topology_audit` runner records the ordered radii, verifies
received sites, checks the global weighted partition and compares
the local opening groups after restricting the domain to the original
OpenCASTp tetrahedra. Reuse the same obstacles in both tests.
The extended limits apply only to this audit. The ordinary checker
limits and the production detectors are unchanged.

The complete `protein_castp3` replay on the `f1342257` production
code reproduced the receipt byte for byte in `MolI_dev@3.14`.
One CPU, one worker and a 3 GiB address-space limit gave 150.88 s
elapsed and 461,996 KiB peak RSS. This includes both OpenCASTp
policies and the independent checker. The local checks covered 88
directed tests, static checks and a scoped Sphinx build of the
27 molecular pages with the five new downloads. Full-suite and
site-wide validation remain outside this case study.

On the protein with CASTp-compatible ProtOr radii, the two modes of
OpenCASTp each select three pockets in two of the ten open regions.
All four voids match individually. The compatible export reproduces
the seven regional records of each server archive. Only the local
calculations expose the actual radius arrays. Treat this result as
case evidence for separating connected parents from local findings.
It does not establish a general performance ranking or qualify
automatic subdivision of a parent into binding sites.

## Matched 1STP audit under #188

The [streptavidin study](../../docs/content/benchlab/molecular/1stp/matched_regions.md)
uses chain A from the same 1STP PDB in both archives. Its digest is
`39c5922d3c24c9b9110fde936915d1904e51d5d929d561035a28f94b626c97a3`.
Keep PDB coordinate-row indices, including when mapping the 16 BTN
positions to the 901-site protein. The TER record creates a difference
between serial numbers and row counts. Keep the 84 water sites out
of these controls. The original 1,001-site panel remains independent.

The runner retains the OpenCASTp source and stock Rust binary pinned
above. The production source is TopoMT `2efd0d21` with SciPy/Qhull.
Each profile uses a separate exact reference built with the received
radii. The study-specific budgets allow 901 centers, 102 triangular
hull facets and 917,504 clipping steps. The largest local comparison
checks an 82-tetrahedron union. No default detector or validator
settings changed.

| Profile | Entire audit (s) | Peak RSS (KiB) | Reverse queries | Disagreements |
| --- | ---: | ---: | ---: | ---: |
| CASTp-compatible ProtOr | 375.26 | 552,872 | 8,296 | 0 |
| Elemental | 352.75 | 528,392 | 8,500 | 0 |
| ProtOr | 313.07 | 559,196 | 8,295 | 0 |

These are single runs on Ixtlilton under `MolI_dev@3.14` on one CPU
with one worker, a 3 GiB address-space ceiling and 780 CPU seconds
per run. They include proposal, independent checking, diagnostics,
temporary proof export, both OpenCASTp policies, DFND and public
registration. They cannot estimate detector throughput.

For the local mouth diagnostic, retain the same three atom indices
while changing the radius array. Check every original mouth triangle
at the actual probe. The 2PK4 shortcut of covering a blocked face
at 1.39 Å would leave the 1STP triangle (846, 854, 865) undecided.
The [weighted triangle test](../../devtools/benchlab/molecular_aperture.py)
starts from the corner atoms. If a candidate for passage collides
with another site, add the blockers and repeat. A bounded search
that exceeds the active-site budget raises an error. Each trial
rebuilds the power planes for its own radius. The [regression tests](../../devtools/tests/test_streptavidin_topology.py)
recheck positive and negative endpoints, exact contact, a blocker
outside the face, local ownership and the biotin control.

The local checkpoint covers 97 directed tests, Ruff, focused mypy,
the offline comparison and report indexes, and a scoped Sphinx build
of all 28 molecular pages. The download check compares the eight
linked 1STP and 2PK4 topology records byte for byte with their
versioned sources. The full test suite and full documentation build
remain outside this comparison.

## Next admissions under #188

The [twenty-system follow-up](molecular_provider_expansion_2027_01_01.md)
extends the corpus and evaluates original AlphaSpace2 and Pocketeer.
The original five-system receipts and their mouth certificates remain
available at this checkpoint.

- Extend the corpus with 1ROP as a small holdout, 1HIV as a separate
  original-server pair, and 5CNA as a larger case. For 1A4J and 1TCD, run
  source preparations separately until a coordinate and atom-identity
  comparison establishes whether the archive difference matters.
- Compare AlphaSpace2 fragments and Pocketeer masks to registered locations
  using their original implementations. The archived Pocketeer 2PK4 handoff
  has its own frame and preparation. A matched replay needs that same frame
  and source correspondence for the other engines.
- Use the archived 2LYZ protein-only routes as controls for MOLE or CAVER.
  For the geometry-only comparison, compare fixed anchors, complete paths,
  opening positions and probe radius. For drug-design relevance, freeze
  deposited ligand or fragment positions separately from the receptor input
  and evaluate their assigned subpocket against the original rankings.
- Treat differences in region count or clustering as observations first.
  Record a defect or advantage only after isolating preparation, region
  definition or implementation and following the
  [comparative findings protocol](../comparative_findings.md).
