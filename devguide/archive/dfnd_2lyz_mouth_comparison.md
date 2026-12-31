---
summary: Locate both original 2LYZ mouths and account for their relationship to the strict DFND opening.
issue: https://git.uibcdf.org/MolI/topomt/issues/190
status: resolved
opened: 2026-12-06
closed: 2026-12-31
severity: medium
verification: measured
area: [dfnd, benchlab]
guard: devtools/tests/test_matched_passage_evidence.py::test_two_lysozyme_mouths_have_an_interior_detour_and_common_hull_exit
normative:
blocked_by: []
supersedes: []
---

# Where do the two reported lysozyme mouths lead?

## What

In the [frozen molecular pilot](../DFND/corrections/protein_pilot.md), both
engines received the same 1,001 heavy-atom centers and radii from 2LYZ at a
1.4 Å probe. The two-mouth OpenCASTp channel shares six of its fourteen
carrier tetrahedra with strict DFND component 8, which has one connected hull
opening. Establish what each mouth is, where it lies, and which interior
locations can communicate through it.

## How

1. Start from the [pilot record](../DFND/corrections/protein_pilot_2026_12_02.json)
   and its driver. Check the model and probe identities. Keep chain, water
   exclusion, radii, coordinates and units fixed. Verify spatial registration
   on the saved 1CRN void match before interpreting the 2LYZ mouths.
2. Recover the two OpenCASTp mouth supports in its `literature` definition
   and the DFND hull-opening patches in `shared_faces`. Compare their
   locations in 3D even where the triangulations differ. Declare the same
   interior anchors and exterior for a physical comparison. Check whether
   distinct inner mouths join before reaching the DFND hull and whether each
   mouth connects to the chosen interior region.
3. For each positive passage, supply an all-atom continuous path with
   clearance. For each disconnection, supply a complete barrier or independently
   checked region certificate on the stated domain. A failed search or a crop
   that cuts off possible detours leaves the result unresolved. If a common
   model still leaves disagreement, vary one boundary or numerical convention
   at a time and retain the original results.

## Why

This is a specific molecular case where matching carrier atoms points to a
location worth studying, yet the public mouth counts differ. The comparison
can teach us how to interpret the surface on which a mouth is measured.

## What was refuted

Sharing six tetrahedra establishes a spatial association. The pilot did not
determine whether either method missed a passage. A count of shared carriers
cannot locate both mouths or establish their connectivity.

## Scope and exclusions

This is queued for the molecular phase after the synthetic work. The 1CRN
control checks the coordinate mapping only. The comparison concerns one
2LYZ feature and the declared rigid-sphere model.

## Acceptance criteria

Deliver replayable supports, settings and a side-by-side mouth map. For each
mouth give the evidence for location, access and grouping. State whether the
difference follows from the measurement definition, a demonstrated discrepancy,
or a limit of the available evidence. Record failed proof attempts and what
remains possible when the reference budget is insufficient. Follow the
[comparative findings protocol](../comparative_findings.md) for any scoped
advantage or limitation.

## 31 December 2026 replay

The [1CRN control](../../docs/content/benchlab/molecular/1crn/index.md)
locates an exact free witness in a common carrier. The
[2LYZ comparison](../../docs/content/benchlab/molecular/2lyz/index.md)
places the two OpenCASTp inner mouth witnesses in DFND component 8 and
verifies collision-free continuous paths between them and to one common
hull patch. The receipt includes the colliding direct chord and the
recovered strictly interior detour. The explanation applies to the
archived inputs and the reported mouth counts. Broader volume or
biological comparisons remain separate.

## Resolution on 31 December 2026

The [independent check](../../devtools/tests/test_matched_passage_evidence.py)
reconstructs both source maps and radii, verifies the 1CRN void witness,
and checks exact triangle membership on all three internal mouth carriers.
In 2LYZ both routes end on the shared edge 368–556 of two triangles in
opening 15. Both planes support the complete center set. The five interior
segments pass strict all-atom clearance tests. Each vertex is strictly
inside a tetrahedron of source centers. SciPy proposes the tetrahedra
and rational containment and face tests establish the interior claim.
The count difference is explained for this site. Provider accuracy in
general and full-volume correspondence remain outside the comparison.
