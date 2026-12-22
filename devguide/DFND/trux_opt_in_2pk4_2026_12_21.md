# Experimental T-Rux intake on the archived 2PK4 frame

21 December 2026 · [TopoMT #198](https://git.uibcdf.org/MolI/topomt/issues/198)
· [Receiving contract](trux_receiving_contract.md)

## Use the experimental receiver

Run with the shared T-Rux editable in `MolI_dev@3.14`. Keep the default
`DFNDMeshConfig()` for the SciPy/Qhull reference. Opt in for one capture
through the ordinary DFND entry point.

```python
import topomt as tpm
from topomt.dfnd import DFNDMeshConfig, DFNDQuery

result = tpm.get_topography(
    '2pk4.pdb',
    method='dfnd',
    mesh_config=DFNDMeshConfig(triangulation_provider='trux'),
    query=DFNDQuery(probe_radius=0.14, connectivity_policy='shared_faces'),
    backend='rust',
    workers=1,
)
print(result.dfnd.dfn.parameters['triangulation_provider_info'])
```

The mesh provider and strict clipping backend are independently selected.
T-Rux input is the unweighted, C-contiguous buffer of prepared centers in
nm, in TopoMT's original local row order. TopoMT retains the source atom map,
radii, probe and all DFND geometry. It validates site coverage, positive
orientation, reciprocal neighbor columns and manifold face incidence,
as well as the alignment and first appearance of face and edge IDs.
The receiver consumes the validated tables and copies the retained arrays
into its immutable snapshot. It calculates gate and intrusion batches in
the established lexicographic face order. The mesh identity, captured
parameters and software attribution record the loaded binary and tie policy.
A reprobe reuses the captured triangulation.

T-Rux uses strict ties by default. `trux_tie_policy='symbolic'` requests its
coordinate-ordered tie resolution without moving atoms. Numerical row IDs
are local to each mesh. If the optional provider is unavailable or rejects
the input, the call fails explicitly. A separate call with `DFNDMeshConfig()`
selects Qhull. The receiver depends on the installed private editable and
uses one T-Rux worker.

## 2PK4 comparison

Use frame 0 of `2pk4.pdb` from the tracked
[`2pk4.zip`](../../topomt/data/CASTp_3.0_server/2pk4.zip). The receiver uses
745 non-hydrogen atoms and element vdW radii with a 1.4 Å probe. This archived
case represents a routine protein pocket query in TopoMT. The exact PDB
member has SHA-256
`491d6fc18883b7b3f82c8b9c85023129a7390c7120ba94eb16b199801f2ee1c1`.
The T-Rux checkout was `5c0923603fb5a65ac52ec286c014c2513eebf5ec`, with a
local change to `devguide/plan.md`. `trx.provider_info()` reported version
`0.1.0` and native SHA-256
`ea659759ac95fde32b956ce48c384f601c42a87a848edbda86aaeca711cb5774`.
Both arms used the isolated strict clipping binary with SHA-256
`98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2`.

| Provider | Preparation (s) | Strict query (s) | Public projection (s) | Total (s) |
| --- | ---: | ---: | ---: | ---: |
| SciPy/Qhull | 0.961 | 3.335 | 0.260 | 4.636 |
| T-Rux with checked handoff | 0.944 | 3.242 | 0.235 | 4.420 |

Each column is the median of three alternating pairs on one CPU with one
worker and one numerical thread. Preparation includes reading and selecting
the molecular frame, triangulation, validation for T-Rux and constructing
the DFND substrate. Every observation reruns preparation and the strict
query. Median totals use per-run wall time. Fingerprinting runs outside the
timed sections. Peak RSS across both arms and fingerprints was 378,380 KiB.
The difference in complete-query time falls within the observed run-to-run
variation. An earlier set of three pairs on the same runtime code gave
4.425 s for SciPy and 4.456 s for T-Rux. The strict query accounts for about
three quarters of elapsed time.

The normalized meshes have 4,782 tetrahedra and identical neighbor
incidence. Gates and edge records agree by source support, including all
incident tetrahedra and edge lengths. The wet graph has 692 regions in
16 components and 13 openings. Cells, patches, seams, opening ownership
and component support match across all repetitions. The dry graph agrees
on 4,168 cells, 8,056 edges and four components. `Topography` registers
13 pockets, 13 mouths and three voids. Public atom memberships and pocket–mouth
relations match, as do the sampled solvent volumes, mouth areas and minimum
gate radii at 12 decimal places in nm-based units.

```bash
python -m devtools.benchlab.trux_provider "$scratch/2pk4.json" --repetitions 3
```

[Timing and equality receipt](../evidence/trux_opt_in_2pk4_2026_12_21.json)
has SHA-256 `ee26f3adca7fc3e493cecc8c8c98a77c8cfc5cd6985e4d66b05cdd0e48c37349`.
The experiment confirms the receiver on this frozen frame. The control tests
also cover explicit ties, missing installation, rejected topology and a
return to SciPy. The earlier 3PTB, 5CNA and 2LYZ studies give the separate
prototype comparisons. A longer frame sequence and held-out tied meshes
remain useful for qualification. Keep the incident locator and final
cospherical labels as separate receiving experiments under T-Rux #2 and #3.
The [strict spatial clipping follow-up](indexed_spatial_clipping_2026_12_21.md)
reduces repeated native work within local partitions and compares the raw
wet and dry results and public registrations on fixed SciPy meshes.
The 2PK4 case gives no new provider request for T-Rux.

The focused Python 3.14 run passed 99 tests. Ruff and both offline report
checks passed. Targeted mypy passed on the new modules and configuration.
A wider comparison reproduced the 11 typing diagnostics already present
at the base revision, with no new diagnostics.
The [installed wheel check](route_access_profile_results.md#documentation-and-installed-wheel-check)
reproduced the symbolic separated-gates case with the shared editable.

## Face label restoration and a wall event control

[T-Rux PR #9](https://git.uibcdf.org/MolI/trux/pulls/9) proposes the
optional byte array in unique-face table order. The reported isolated
build gives zero final cospherical faces on separated gates despite
two construction ties. Both symbolic orders of rough surface give
141 identical parent supports and 112 internal cospherical faces.
The dry graph still identifies the distinct subdivisions. Use the
labels as diagnostics on the declared controls, as discussed in
[TopoMT #198](https://git.uibcdf.org/MolI/topomt/issues/198).

The active editable still reported `0.1.0` and native SHA-256
`ea659759ac95fde32b956ce48c384f601c42a87a848edbda86aaeca711cb5774`.
On the raised-wall control, SciPy/Qhull produced 26 tetrahedra and
the editable T-Rux provider with symbolic ties produced 24. They
returned the same two wall events, atom pairs, geometric bounds
and sectional samples with the Rust clipper. Gap region IDs refer
to each capture's own mesh. [Wall study](public_wall_events.md).
