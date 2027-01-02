# Twenty-system BenchLab provider panel

The [expanded molecular study](../../docs/content/benchlab/molecular/provider_comparison_20.md)
extends the [five-case protocol](molecular_provider_panel_2027_01_01.md)
under [#188](https://git.uibcdf.org/MolI/topomt/issues/188). It keeps that
study's certificates and original receipts available. Here the new
question is where original Pocketeer residue pockets and AlphaSpace2
beta sites register in strict DFND.

## Selection and receiving

The 20 archived frames combine the original five with 15 more. The
extension includes a small holdout (1ROP), a CASTp3/Fold pair (1HIV),
a large structure (5CNA), varied inputs with different bound species,
and related structures such as 1IFB/2IFB and 3PHV/4PHV. Structures and
preparations were selected before measuring agreement. Related structures
do not constitute independent statistical replicates.

Use the archived PDB payload for each case, including its deposited
heavy-atom waters, ligands and ions. DFND and OpenCASTp share the
ordered coordinates, radii and 1.4 Å probe. Pocketeer 0.4.0 receives
the same atom axis. Its hydrogen, water and heteroatom filters are
explicitly off and its other options use the original defaults.
AlphaSpace2 0.1.2 receives the same ordered atom selection via MDTraj.
Retain every original pocket with an alpha site by using TopoMT's
`min_vertices=1` receiving threshold. No binder is supplied.
Keep the full and receptor-only preparations distinct.

For each original pocket, keep its source ID, membership and number
of reported sites. Take up to three centers in the provider's order
(first, midpoint and last, without duplication). Use alpha-sphere
centers for Pocketeer and beta-site centers for AlphaSpace2. A
sample has a recorded steric fit, hull location and optional owner in
Topography. Verify the first example of each observed
fit/ownership/exterior combination per provider and system with the
independent exact all-atom clearance calculation. Keep this local
check separate from claims about whole regions, escape paths,
volumes, missed pockets or predictive performance.

The receipts retain the prepared atom-array identity, original
server archive hashes, executable and source identities, exported
atom-record hashes and primary artifact hashes. Original residue
membership, reported centers and Delaunay carrier vertices retain
their roles. A shared atom supports candidate discovery. A sampled
center with definite fit and an assigned owner establishes a spatial
correspondence at that position. Several pockets may lead to one
feature, and sites in one pocket may lead to several features.

## Reproduction

Use the `--expanded` mode of
`devtools.benchlab.provider_molecular_panel` with the stock Rust DFND
clipper, the pinned OpenCASTp export and the original fpocket executable
from the [first study](molecular_provider_panel_2027_01_01.md). Install
the optional engines in an isolated overlay and put it on
`PYTHONPATH`; the shared development environment remains the base.
The runnable selection is `EXPANDED_CASES` in the benchmark module.
Pass a fresh .json.gz path to `--output` when using a new build.

For the original providers, use the Pocketeer 0.4.0 PyPI wheel and
Biotite 2.0.0, with Biotraj 1.2.2 built from its original source
distribution. The Pocketeer wheel metadata gives 0.4.0 while its
imported `__version__` is 0.3.0. Use the distribution version and
record the executing source hash. Use the retained AlphaSpace2
0.1.2 wheel from the [original receiving qualification](../alphaspace2/installed_receiving_checkpoint.md)
with MDTraj 1.11.2. Neither original scientific package source was
modified.

| Input or loaded artifact | SHA-256 |
| --- | --- |
| Pocketeer 0.4.0 PyPI wheel | `c814c4eadc461c15b032fbca84a7a2a862dc0654cbea1ad8c541bacf849bd897` |
| Biotite 2.0.0 CPython 3.14 PyPI wheel | `36f8d3fb0f85691abe81e29a1f0af2c72d5bf29908b01c333d81fe4cecfc1a73` |
| Biotraj 1.2.2 original source distribution | `4bcba92101ed50f369cc1487fb5dfcfe1d8402ad47adaa9232b080553271663a` |
| Biotraj 1.2.2 local CPython 3.14 wheel | `34cb62bbe28e049525f7e469efb931c4af97097bfe3fbaa1523ce47b61530273` |
| AlphaSpace2 0.1.2 retained original-source wheel | `82933999551c2ef67b7c24fbf7214c3e775a55b37a297f418cff73e383a69eff` |
| Stock DFND Rust clipper | `dc1b57e0c4a2e306da4fe993569146166a03a50f06ec97cbeea313eb7e2124a8` |
| Original fpocket executable for this run | `58f9b2e8c94b1d677861d74ec4b0a86847bf13bc0d99bdf6ca81c242e5e73a6c` |

Build Biotraj with Cython 3.2.6 and setuptools-scm 9.2.2. Set
`SETUPTOOLS_SCM_PRETEND_VERSION_FOR_BIOTRAJ=1.2.2` for the detached
source distribution build. The import overlay also used atomview 0.1.1,
py3Dmol 2.5.3 and configargparser 0.0.2. TopoMT's existing AlphaSpace2
adapter supplies the NumPy and MDTraj compatibility at runtime.
The adapter verifies the ordered loaded coordinates after MDTraj
parses the PDB. MDTraj still emitted residue-number warnings for
3PTB's insertion codes. Original AlphaSpace2 also emitted unbound
occupancy divide warnings. The comparison uses site coordinates and
does not interpret undefined occupancy as a numeric score.

The 20 runs used one worker and one numerical thread each, with at
most two concurrent processes. The maximum resident memory was
2,412,932 KiB on 5CNA, the 7,830-atom case.

## Preparation control for 2PK4

The archived frame contains 745 heavy atoms. Pocketeer returns zero
pockets in the matched full-input run. In the 630-atom protein-only
cut of that same frame, Pocketeer returns three pockets and each has
a sampled sphere center assigned to a DFND pocket. AlphaSpace2 reports
72 original groups on the full input and 61 on the protein-only input.

To reproduce the smaller cut, read the same PDB using the panel's
`_archive_pdb` and pass `PROTEIN_SELECTION` from
`static_molecular_panel` to `_capture`. Pass the resulting topology,
its exact atom model and its parent table to `compare_probe_sites`.
The prepared atom arrays match the 1.4 Å protein-only arrays in
`2pk4/static_panel_v1.json`. This control is distinct from the archived
Pocketeer frame used in the earlier prepared-source handoff.
