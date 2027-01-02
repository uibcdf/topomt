# Molecular comparison across 20 structures

The expanded panel compares DFND, OpenCASTp, fpocket, Pocketeer and
AlphaSpace2 on the 20 archived structures below. It also includes the
available original CASTp3 and CASTpFold files. The
[five-structure study](provider_comparison.md) retains the earlier
point and hull-opening certificates.

## Common input and measurements

Each structure uses the archived frame and its deposited heavy atoms,
including any ligands, water and ions. DFND and OpenCASTp share the
coordinates and atomic radii and use a 1.4 Å probe. fpocket, Pocketeer
and AlphaSpace2 receive the same atom records and apply their original
site-generation rules. Pocketeer's atom filters are explicitly disabled
to preserve that atom axis. AlphaSpace2 runs without a binder, and
the receiving threshold keeps every original pocket with an alpha site.

The table counts original records. For Pocketeer and AlphaSpace2 the
parenthesized value counts pockets with at least one sampled center
that fits the 1.4 Å probe and has an owner in Topography. We sample
up to three centers per pocket from the provider's ordering, using
Pocketeer alpha spheres and AlphaSpace2 beta sites. For each structure
and provider, the first example of each observed fit, ownership and
exterior combination is checked against all expanded atoms with exact
arithmetic. This measures correspondence at specific positions.
Estimating sensitivity requires separate ligand-site annotations
and a predefined scoring criterion.

## Results

DFND and OpenCASTp share a tetrahedral carrier for **564 of 637**
OpenCASTp regions. Each common carrier identifies a candidate location
for comparing the two regions. CASTpFold contributes original records
for all 20 structures, with CASTp3 archives available for four.

Pocketeer locates at least one sampled center in DFND for **21 of 23**
reported pockets (**56 of 69** centers). It reports zero pockets in
nine systems on this full-input profile. AlphaSpace2 locates
**1,452 of 2,412** original groups (**2,988 of 5,721** sampled sites).
Of the remaining sampled AlphaSpace2 sites, 2,732 are free outside
the atomic-center hull and one overlaps an expanded atom. We verified
61 positions with the independent all-atom calculation.

5CNA illustrates the difference in grouping. All five Pocketeer
pockets and 323 AlphaSpace2 groups have at least one sampled center
in the same DFND feature, `POC-1`. In 1SNC, samples from one
Pocketeer pocket register to two different DFND features. The
[2PK4 preparation control](2pk4/index.md#expanded-molecular-comparison)
shows that three Pocketeer pockets appear when only the protein is
retained in the same archived frame. The exact coordinates and
separate input digests are available for each observation.

| Structure | Atoms | DFND features | OpenCASTp regions with shared carriers | CASTp3 / Fold | fpocket | Pocketeer (located) | AlphaSpace2 (located) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [1BRQ](1brq/index.md) | 1,463 | 23 | 39/41 | — / 20 | 8 | 2 (2) | 134 (111) |
| [1CRN](1crn/index.md) | 327 | 10 | 2/2 | — / 1 | 0 | 0 (0) | 38 (9) |
| [1HEL](1hel/index.md) | 1,186 | 26 | 24/26 | — / 12 | 5 | 0 (0) | 108 (67) |
| [1HFC](1hfc/index.md) | 1,360 | 43 | 24/28 | — / 20 | 0 | 0 (0) | 110 (55) |
| [1HIV](1hiv/index.md) | 1,665 | 52 | 28/35 | 17 / 17 | 4 | 2 (1) | 131 (63) |
| [1IFB](1ifb/index.md) | 1,109 | 41 | 23/27 | — / 10 | 3 | 1 (1) | 95 (43) |
| [1ROP](1rop/index.md) | 495 | 20 | 7/8 | — / 3 | 5 | 0 (0) | 62 (29) |
| [1SNC](1snc/index.md) | 1,190 | 29 | 21/22 | — / 14 | 7 | 1 (1) | 103 (60) |
| [1STN](1stn/index.md) | 1,174 | 28 | 21/25 | — / 18 | 4 | 1 (1) | 106 (51) |
| [1STP](1stp/index.md) | 1,001 | 24 | 9/10 | 9 / 9 | 3 | 1 (1) | 92 (46) |
| [2IFB](2ifb/index.md) | 1,136 | 36 | 22/26 | — / 17 | 1 | 0 (0) | 99 (42) |
| [2LYZ](2lyz/index.md) | 1,102 | 33 | 23/26 | — / 12 | 6 | 0 (0) | 95 (51) |
| [2PK4](2pk4/index.md) | 745 | 16 | 19/19 | 7 / 7 | 3 | 0 (0) | 72 (41) |
| [3PHV](3phv/index.md) | 758 | 17 | 19/20 | — / 13 | 7 | 5 (4) | 89 (47) |
| [3PTB](3ptb/index.md) | 1,701 | 39 | 26/27 | 27 / 27 | 2 | 1 (1) | 121 (56) |
| [4CA2](4ca2/index.md) | 2,133 | 52 | 42/48 | — / 33 | 6 | 1 (1) | 157 (102) |
| [4PHV](4phv/index.md) | 1,716 | 38 | 23/27 | — / 24 | 4 | 0 (0) | 131 (70) |
| [5CNA](5cna/index.md) | 7,830 | 123 | 139/160 | — / 122 | 34 | 5 (5) | 443 (360) |
| [5DFR](5dfr/index.md) | 1,343 | 20 | 37/42 | — / 16 | 15 | 0 (0) | 135 (106) |
| [8RAT](8rat/index.md) | 951 | 17 | 16/18 | — / 12 | 5 | 3 (3) | 91 (43) |

## Replay

Use the stock Rust clipper, the pinned OpenCASTp export and original
fpocket binary in the [five-structure recipe](provider_comparison.md).
Run with Pocketeer 0.4.0 and AlphaSpace2 0.1.2 available in an isolated
overlay. The original reports and documented versions of those
engines are preserved in the case receipts.

    python -m devtools.benchlab.provider_molecular_panel 1stp --expanded \
        --fpocket /path/to/fpocket/bin/fpocket

The case links above lead to compressed machine-readable receipts.
The expanded run preserves sampled points, steric status, memberships,
source hashes and the common-input identity. Use `--output` with a
new .json.gz destination to retain results from a different build.
