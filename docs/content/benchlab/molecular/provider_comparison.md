# Comparing pockets and passages across five protein structures

Two methods can find the same part of a protein and divide it differently.
This study asks where DFND, OpenCASTp and original fpocket locate their
findings, and how these findings relate to the original CASTp3 and CASTpFold
records. It checks selected disagreements using the geometry of the
archived molecules and a 1.4 Å spherical probe.

The [expanded twenty-structure panel](provider_comparison_20.md) includes
original Pocketeer and AlphaSpace2. This page retains the focused
geometric checks for the initial cases.

## Controlled comparison

DFND and OpenCASTp receive the same coordinates and van der Waals radii
from MolSysMT, in the same atom order. We use frame zero from the archived
PDB and retain all its heavy atoms, including any deposited ligands, waters
and ions. DFND uses SciPy/Qhull and strict shared-face connectivity.
OpenCASTp uses its `literature` definition. Original fpocket receives
the same selected atom axis and uses its own alpha-sphere defaults.
For CASTp3 and CASTpFold we read the original server result files and
retain the quantities as reported by each server.

| Structure | DFND pockets / channels / voids | OpenCASTp regions | OpenCASTp regions with a common carrier | CASTp3 / CASTpFold rows | fpocket pockets |
| --- | ---: | ---: | ---: | ---: | ---: |
| [1CRN](1crn/index.md) | 9 / 0 / 1 | 2 | 2 | — / 1 | 0 |
| [1STP](1stp/index.md) | 22 / 0 / 2 | 10 | 9 | 9 / 9 | 3 |
| [2LYZ](2lyz/index.md) | 21 / 2 / 10 | 26 | 23 | — / 12 | 6 |
| [2PK4](2pk4/index.md) | 13 / 0 / 3 | 19 | 19 | 7 / 7 | 3 |
| [3PTB](3ptb/index.md) | 24 / 1 / 14 | 27 | 26 | 27 / 27 | 2 |

A common carrier means that a tetrahedron from each method uses the
same four original atom indices. **79 of 84** OpenCASTp regions share
at least one such carrier with a DFND feature. The remaining five require
a coordinate-based correspondence check. Shared carriers also allow a
many-to-one result. All 19 OpenCASTp regions in 2PK4 share carriers with
seven DFND features. These counts measure candidate correspondences.
Each method's volume and extent require their own measurements.

In the three cases with both original server files, the two servers
report the same mouth counts per row and the same retained atom lists
or labels. The 3PTB and 2LYZ PDBs contain insertion codes. For these
structures the original CASTp labels are retained without using them
as DFND atom indices. Independent comparisons use OpenCASTp's
source-indexed geometry and the fpocket submission map.

## What the validator can tell us

For selected common carriers we check exact tetrahedron containment and
whether a 1.4 Å probe fits at a fixed point, using all retained atoms.
For differing mouth counts we sample original OpenCASTp mouth triangles
and check whether the resulting free points are on the atomic-center
hull. We independently verify exterior rays from sampled DFND hull
openings. A ray at an opening and a continuous path from the original
anchor to that opening are recorded separately.

- **1STP.** One OpenCASTp pocket shares five carriers with `POC-1`.
  An exact witness fits a probe of at least **1.447553 Å**. The sampled
  alpha-sphere center from each of the three fpocket pockets fits at
  1.4 Å and belongs to `POC-1`.
- **2PK4.** One OpenCASTp branched channel shares 24 carriers with
  `POC-1`. Its common witness fits at least **1.649807 Å**. The six
  free samples across the three reported mouths all lie inside the
  hull and register to `POC-1`. Its one connected DFND hull opening
  has a certified outward ray.
- **3PTB.** One OpenCASTp pocket shares six carriers with DFND
  `CHA-1`. Its common witness fits at least **1.743835 Å**. The three
  sampled points on the reported mouth lie inside the hull. Each
  DFND hull opening has a certified outward ray. Both original fpocket
  pockets have a sampled alpha-sphere center within `CHA-1`.
- **2LYZ.** With the deposited waters retained, the comparison finds
  three OpenCASTp mouths and two DFND hull openings for the selected
  shared site. The five free mouth samples are internal to the hull.
  There is a certified outward ray from each DFND opening. The
  [separate protein-only study](2lyz/index.md) checks two internal
  mouths and one exterior opening with independently certified paths.

The initial bounded search from the three selected disagreement anchors
left their continuous paths to the hull unresolved. A subsequent
[2PK4 study](2pk4/exit_comparison.md) certifies routes from all seven
reported mouths in the three discrepant features to the same hull exit.
The [matched 2PK4 comparison](2pk4/matched_regions.md) independently
enumerates the regions and openings on five preparations, including
three sets of radii for the same 630 protein atoms. The
[1STP comparison](1stp/matched_regions.md) applies those three profiles
to the same 901 protein atoms and identifies a second local opening at
the biotin site that admits the probe only with elemental radii.
Equivalence of complete region boundaries and volumes remains open.

## Evidence and replay

The original protein archives predate this study. OpenCASTp's inventory
and the TopoMT archives agree byte-for-byte on 95 ZIPs and 91 distinct
PDB payloads covering 89 PDB IDs. The receipts record the particular
input and prepared model, original source records and exact checks.

{download}`1CRN receipt <1crn/provider_panel_v1.json>` ·
{download}`1STP receipt <1stp/provider_panel_v1.json>` ·
{download}`2LYZ receipt <2lyz/provider_panel_v1.json>` ·
{download}`2PK4 receipt <2pk4/provider_panel_v1.json>` ·
{download}`3PTB receipt <3ptb/provider_panel_v1.json>`

The replay uses the stock Rust clipper from
`devtools/benchlab/rust_clipping`, OpenCASTp commit
`a5422a58f834b75d61711a02c2b76d03c849e967` and fpocket commit
`4bb0d8447f62fee77e2c3c29f54b5fcaf5e2c066`. On this Linux build
GCC 15.2.0 needed `-Wno-error=incompatible-pointer-types` to compile
unmodified fpocket source. Build in disposable copies with one
worker and one numerical thread. From the TopoMT repository, add the
stock clipper and pinned OpenCASTp source to `PYTHONPATH`, then run

    python -m devtools.benchlab.provider_molecular_panel 1stp \
        --fpocket /path/to/fpocket/bin/fpocket

The generated fpocket input has dated metadata. Replay compares the
hash of the ordered atom records separately from the complete export.
Use `--output` with a fresh path to retain evidence from a different
build. Pass `--inventory` with OpenCASTp's
`devguide/artifacts/server_benchmark_inventory_2026_10_04.json` to check
the complete archived corpus.
