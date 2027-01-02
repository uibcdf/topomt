# First matched molecular BenchLab panel

**1 January 2027.** The [synthetic catalogue](catalogue_relief_interfaces_2027_01_01.md)
covers all 72 distinct inputs. This panel reuses the
[three molecular pilots](mouth_extent_and_molecular_pilot_checkpoint.md) as
fixed-coordinate controls. The [static route](../topography_implementation_route.md#ten-milestones-for-the-static-handoff)
governs public delivery. Compare each observable at its own scope under
[#188](../pending_proposals/dfnd_comparable_observables.md).

| Step | Delivery | Acceptance |
| ---: | --- | --- |
| 1 | Freeze the inputs and preparation | Identify each archive, PDB, original atom map, frame, selection, radii and probe by explicit settings and hashes. |
| 2 | Reproduce strict public results | Match wet and dry incidence, per-parent source support and mouth identity. Read the same data after saving the captured result. |
| 3 | Run a matched OpenCASTp comparison | Give the pinned original Python implementation the same prepared arrays at 1.4 Å for all three structures. Preserve its definitions. |
| 4 | Verify the crambin control | Locate the fixed 1CRN void witness in the original tetrahedron and reproduce fit, owner and enclosure. |
| 5 | Account for the inner lysozyme mouths | Recheck the detour and routes to one hull opening and bound their clearance independently. Distinguish clearance along that path from the best possible clearance. |
| 6 | Compare the 2PK4 apertures and archived CASTp result | Bind the independent original result to the archive's atom rows, compare spatial support and explain the scope of projected mouth geometry. |
| 7 | Recover wall roles and volume on named parents | Measure independently addressable positive-area wall membership and bounded center volume within the DFND parent. Report the measurement definition and status. |
| 8 | Check the deposited ligand landmarks | On protein-only 2PK4, locate the deposited ACA heavy-atom positions at two probe radii and verify local clearance from all selected protein atoms. |
| 9 | Verify reproducibility and cost | Record fresh single-worker times and peak memory. Replay the receipts from an isolated installation and verify links and downloads. |
| 10 | Document the molecular transition | Make each study navigable in BenchLab and record coverage, method comparisons, outstanding uncertainties and issue ownership. |

The chosen 2PK4 ligand model is the deposited holo frame with the protein
selected separately. It supplies known positions for an occupancy control
under [#39](https://git.uibcdf.org/MolI/topomt/issues/39). The held-out
fragment ranking study under [#191](../pending_proposals/dfnd_fragment_subpocket_accessibility.md)
needs independently defined candidates and an experimental panel. Keep
the pilot and that estimate separate.

## Evidence from the three captures

The [molecular collection](../../docs/content/benchlab/molecular/static_comparison.md)
contains the full receipts and the method-specific aperture definitions.
The driver uses the staged original OpenCASTp package from
`a5422a58f834b75d61711a02c2b76d03c849e967`, with a verified tree digest
`06455729307847d11a07b91129262e77ff90920e9df8aea9a7af4e38c971ee29`.
Recreate that tree by exporting `src` from the pinned revision.
This worked with the locally cached repo while its working files
continued to be available for other development.

| Input | Included sites and source map | DFND wet parents / physical openings | Dry tetrahedra / face edges / banks | Shared-provider carriers |
| --- | --- | --- | --- | --- |
| 1CRN | 327, all coordinate rows | 10 / 9 | 1,839 / 3,571 / 1 | 2 of 2 OpenCASTp features |
| 2LYZ | 1,001, protein selection | 32 / 22 | 5,781 / 11,165 / 3 | 15 of 17 OpenCASTp features |
| 2PK4 | 745, all coordinate rows | 16 / 13 | 4,168 / 8,056 / 4 | 19 of 19 OpenCASTp features |

A shared carrier matches the four source atoms. The table counts
matched features on the OpenCASTp side, including those with
several possible DFND counterparts. The archives and the
observations retain the per-feature intersections.
The original CASTp file comparison on 2PK4 uses the complete bound
745-atom axis. Its seven original rows retain their own lining
labels. Five have shared source atoms with a DFND carrier list.
The archived preparation and physical meaning of each CASTp
measurement qualify any further numerical comparison.

For route clearance, minimize atom-to-segment squared distance
exactly for each atom. Calculate an outward interval for the
square root minus that atom's radius, and take the minimum across
all atoms and segments. Strict fit excludes tangency. The detour
and exit paths for 2LYZ reuse the independent hull-incidence
checks in [#190](../archive/dfnd_2lyz_mouth_comparison.md).
The 1CRN witness has independently checked membership in its
matched carrier. The 2LYZ detour clears a probe of at least
1.407419 Å, with the direct chord limited to at most 1.316776 Å.
That is positive evidence for a route at 1.4 Å and a lower bound
on the optimum between those two points.

The [same probe model](../../docs/content/benchlab/molecular/2pk4/index.md)
gives a free area of about 11.298903 nm² for the 66-plane opening
of `POC-1`, and 0.0000751126 nm² for the one-face opening of
`POC-12`. Reconcile every patch bound with the connected opening.
The scoped DFND center volumes for `VOI-1` in 1CRN and `POC-8`
in 2LYZ have their own outward intervals and source-indexed
atom roles. Volume agreement across methods requires a
matched definition and independent reference.

The protein-only 2PK4 captures keep the original 630 atom IDs
and coordinates across both radii. All ACA positions are inside
their center hull. The fixed all-atom reference and the public
point query agree at all 18 positions and probe combinations.
Eight positions reach the exterior at 1.0 Å and five at 1.4 Å.
The five surviving positions share a parent at each cut. Their
official feature IDs are local to those cuts.

## Scope of the next comparison

The clearance limit of a **specified** route and that of an
**optimal** route support different comparisons. Use the 2LYZ
witnesses with a matched exterior for a future MOLE or CAVER
trial under [#188](../pending_proposals/dfnd_comparable_observables.md).
For fragment-scale scoring, select the spatial support and a
matched score before seeing the held-out poses. The deposited
2PK4 control qualifies the fixed-point query under
[#39](https://git.uibcdf.org/MolI/topomt/issues/39).
The experimental ranking test in
[#191](../pending_proposals/dfnd_fragment_subpocket_accessibility.md)
remains a distinct delivery.

## Reproduction and performance

Start with the [BenchLab command](../../docs/content/benchlab/molecular/static_comparison.md#reproduce-the-comparison).
Pass `--output path.json` to regenerate a receipt in a fresh path.
Without that option the driver compares its deterministic observations
to the frozen file. Timing output goes to stdout separately.
The [directed tests](../../devtools/tests/test_static_molecular_panel.py)
bind the archives and guard the two geometry meanings, owner
tables and per-radius ligand counts.

On Ixtlilton in `MolI_dev@3.14`, use one worker, one numerical
thread, low scheduling priority and a 3 GiB address-space cap.
The measurements below are single fresh processes and include
preparation and imports in the total. The two providers return
different quantities.

| Case | Strict DFND (s) | OpenCASTp (s) | Full source replay (s) | Peak RSS (KiB) |
| --- | ---: | ---: | ---: | ---: |
| 1CRN | 3.09 | 0.68 | 9.82 | 372,408 |
| 2LYZ | 9.20 | 2.34 | 34.25 | 536,536 |
| 2PK4 | 6.28 | 1.85 | 34.72 | 584,900 |

Detailed roles and volume used 1.66 s for 1CRN and 8.17 s for 2LYZ.
The 2PK4 two-area measurement used 4.80 s, and the two additional
receptor captures used 5.97 s and 5.34 s before locating their points.

The independent [wall-area optimization handoff](https://git.uibcdf.org/MolI/topomt/issues/198#issuecomment-23961)
under #198 applies to a separate consumer build. Its comparison
uses exact wall primitives and the original contact reports.
Review it against the accepted public wall controls when receiving
that optimization. The present panel uses the stock clipper.

## Isolated installation

Start from clean TopoMT revision `95e3bab50f754c5c5e28a9427bb379e57c39ec1f`.
Use the [single-hook wheel recipe](depression_controls_2026_12_31.md#installed-replay)
with versioningit 2.3.0 and the stock companion. The installed VCS,
module and distribution versions agree. The three ZIP files retain
the same bytes as in the source checkout.

| Artifact | SHA-256 |
| --- | --- |
| `topomt 0.5.0+1393.g95e3bab5` | `608384511c6c6e6acdc6499f9d26a2ba369cfe9881629e4f283635fc44001801` |
| Stock Rust companion wheel | `9f11d0de072c7b75f0fae0db4b2a3e82c87822ec438355fe66a91da254e9df4b` |
| Loaded Rust extension | `dc1b57e0c4a2e306da4fe993569146166a03a50f06ec97cbeea313eb7e2124a8` |

Run from outside the checkout, with the installation target
first on the Python path, followed by the pinned OpenCASTp
source directory and the TopoMT checkout for the driver.
Set `target`, `opencastp_source` and `root` to absolute paths.

```bash
PYTHONPATH="$target:$opencastp_source:$root" \
  python -m devtools.benchlab.static_molecular_panel 1crn --installed "$target"
```

Repeat for 2LYZ and 2PK4. The driver checks that the imported
TopoMT, Rust library and PDB archives belong to the installation.

The three installed receipts agree byte for byte after canonical
JSON encoding. Installed wall times were 10.33, 35.50 and 34.45 s,
with peak RSS of 372,268, 537,048 and 584,448 KiB respectively.
The public 1CRN example gave `VOI-1 enclosed` from both source
and the wheel. The directed group passed 132 tests, including
the independent archived path checks and the regressions for
clearance, volumes, apertures, source atom roles and readback.
Repository Ruff lint and formatting, scoped mypy and the two
offline indexes passed.

The one-worker HTML build ran with warnings as errors and notebook
execution disabled. It produced 692 pages. The five affected pages
had 2,876 resolving local links and nine downloads identical to
their source files. Full-suite and release-platform qualification
remain separate checkpoints.
