# T-Rux and SciPy with the current strict clipper

22 December 2026 · [TopoMT #198](https://git.uibcdf.org/MolI/topomt/issues/198)

The selectable T-Rux receiver and SciPy/Qhull read the same archived 2PK4
frame and the same shared prepared 5CNA input as the previous trials. Both
use the Rust clipper built from the current locked source, a 1.4 Å probe,
`shared_faces` and one DFND worker. The comparison ran in
`MolI_dev@3.14` on Ixtlilton with one pinned logical CPU and one numerical
thread. Each row gives the median of three alternating pairs.

| Input and provider | Triangulation | Validate T-Rux tables | Rebuild SciPy tables | Local partitions | Wet graph assembly | Other strict work | Public projection | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2PK4 SciPy/Qhull | 0.015 | — | 0.057 | 1.758 | 0.201 | 1.141 | 0.295 | 4.474 |
| 2PK4 T-Rux | 0.056 | 0.013 | — | 1.667 | 0.180 | 1.063 | 0.262 | 4.192 |
| 5CNA SciPy/Qhull | 0.176 | — | 0.743 | 30.416 | 2.239 | 12.392 | 3.407 | 56.605 |
| 5CNA T-Rux | 0.614 | 0.125 | — | 31.719 | 2.149 | 11.792 | 3.422 | 57.198 |

Times are seconds. Local partitions measure the time advancing the
stream of per-tetrahedron incidences. Wet graph assembly includes patch
and seam work outside that stream. Other strict work includes the
remainder of the strict query, including dry graph construction. The
receipts also separate input preparation and other substrate work.
The total includes those phases. Per-column medians can come from
different observations.

| Input | Sites | Tetrahedra | Wet regions / components | Physical openings | Dry cells / components | Registered features |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| 2PK4 | 745 | 4,782 | 692 / 16 | 13 | 4,168 / 4 | 13 Pockets, 13 Mouths, 3 Voids |
| 5CNA | 7,830 | 51,985 | 4,913 / 123 | 30 | 47,620 / 4 | 30 Pockets, 30 Mouths, 93 Voids |

All 14 recorded comparisons agree on each frame across both providers and
all repetitions. They include the prepared arrays, normalized tetrahedra
and reciprocal neighbor incidence, edge atom pairs, incident cells and lengths, wet
and dry topology, patches, seams, original opening ownership, and the
public memberships by source atom. The sampled public numeric descriptors
agree after rounding at 12 decimal places in their nm-based units.
Peak process RSS was 379,392 KiB for 2PK4 and 1,273,004 KiB for 5CNA.

The 5CNA mesh-preparation median drops from 8.437 to 7.428 s with T-Rux.
Total time was 0.282 s lower in the 2PK4 panel. The 5CNA totals overlap
across providers. The largest measured phase on both frames is the local
DFND partition. Triangulation and table validation take under 2% of the
T-Rux total. Local strict geometry in TopoMT is the measured performance
priority after this comparison. The existing T-Rux
incident-location and final cospherical-face contracts have their own
consumer criteria. SciPy/Qhull remains the reference and T-Rux is opt-in.

## Runtime and reproduction

The T-Rux editable points to checkout `5c0923603fb5a65ac52ec286c014c2513eebf5ec`
with a local documentation change. The loaded provider reports version
`0.1.0` and SHA-256
`ea659759ac95fde32b956ce48c384f601c42a87a848edbda86aaeca711cb5774`.
The current standalone Rust clipper SHA-256 is
`bc717d545e558db12871b1eca635244e1b0181bf74bb01e8dbe29092b1746980`.
The [2PK4 receipt](../evidence/trux_current_clipper_2pk4_2026_12_22.json)
and [5CNA receipt](../evidence/trux_current_clipper_5cna_2026_12_22.json)
retain individual timings, source hashes and normalized fingerprints.
The measured driver is preserved at `9868ed3b`. The follow-up adds
checks that the expected table phase ran and that the clipper is
a file-backed extension.
The [2PK4 profile on the earlier clipper](trux_opt_in_2pk4_2026_12_21.md)
and the [prototype on 5CNA](trux_receiving_contract.md#local-replay) are
historical comparators.

```bash
python -m devtools.benchlab.trux_phase_replay 2pk4 2pk4.json
python -m devtools.benchlab.trux_phase_replay 5cna 5cna.json
```
