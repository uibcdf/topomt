# Localize the core from approaching corridors

21 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[BenchLab control](../../docs/content/benchlab/synthetic/branched_tube_y/corridor_core.md) ·
[Terminal incidence and its localization limit](terminal_incidence.md).

The [registered protocol](../../docs/content/benchlab/synthetic/branched_tube_y/corridor_core_protocol.md)
separates point localization, continuous probe access and physical
extent. Start with a strict three-mouth parent. The enclosing hull is
the captured atomic-center hull. At each mouth, each distinct carrier
triangle contributes its area-weighted inward normal once. Use the
highest-clearance native patch witness as the entrance trial.

At depths `r/2`, `r` and `2r`, trace a connected section from
the opening inward. Integrate area and first moments of the selected
free piece. Keep its centroid only if it and the segment from the
previous station are admissible. Check the selected piece against
independently clipped power cells. A section that reaches a free
part of the hull laterally leaves the trial unresolved. The centroids
and routes use strict all-atom clearance in the captured frame.

Fit the two sets of approach lines independently. For a stationary point
$p_i$ and a direction $v_i$, the squared contribution is

$$
\left\|\left(I-\frac{v_i v_i^\mathsf{T}}{v_i^\mathsf{T}v_i}\right)
(x-p_i)\right\|^2.
$$

Sum the three projectors and solve the resulting three-dimensional
linear system in rational arithmetic. A singular system leaves an
undetermined direction. Preserve each fitted location and the
per-line residuals. Require inward continuation, a free center in the
expected strict component, and a clear polyline to each original
opening. The independent topology checker rematches the three ends and
the center. Candidate normals and positions use the finite stated
representation. All fit, clipping and clearance decisions use those
received coordinates.

Use the accepted center-to-station segments to propose actual cut
planes at `r` and `2r`. Construct their common arrangement and
verify the connected pieces and open portal incidence with the separate
rational reconstruction. Score origin membership afterwards. Replay the
earlier Y cut alternatives with the new anchor, checking all their
original pieces and selected portals before comparing membership.

## Observations and current scope

At 2.35 Å, the two accepted centers on the Y are 0.940449 and
0.143836 Å from the independent construction point. The previous
graph witness is 4.444733 Å away. The four geometrically proposed
cuts separate all three original mouths and enclose the appropriate
fit as well as the construction point. All four cut arrangements
delimit different central supports. The three satellites admitted
from the earlier graph frontiers contain neither geometric fit.

At 2.40 Å the shallow and deep errors are respectively 0.888102 and
0.156867 Å. Its four new cut candidates also meet the direct-arm
criterion and contain both the corresponding fit and the construction
point. Both fits on the unequal and narrowed forks coincide with the
independent center. Their four section candidates reduce to two
compatible extents per geometry.

In the reserved dogleg the independent reference confirms three mouths,
one finite component and the reference voxel at the original site.
Both fits exceed the declared line residual budget and abstain from
localization. The two-mouth bend triggers the opening-count guard.

The experiment evaluates straight approaches to one three-mouth
component. The [turning-route follow-up](turning_routes.md) localizes
two doglegs and compares admitted extents at fixed cut positions
across radii. The present straight fit gives the closer estimate on
the Y at 2.35 Å. Distinct admitted extents and the typed containment
condition remain explicit before public feature promotion.

## Replay

Use `MolI_dev@3.14`, SciPy/Qhull and a single worker. The
[runner](../../devtools/benchlab/corridor_core_study.py) accepts a
verified full-hull certificate, or builds it from the immutable
model. The shared certificates for the Y are recorded in the
[boundary comparison](boundary_alternatives.md#reproduction-and-resources).
Those for the unequal, narrowed and matched bend controls are in the
[incidence record](terminal_incidence.md#reproduction).

```bash
D=/fast_data_2/MolI/topomt/local_data/benchlab
Y235="$D/boundary-alternatives-2026-12-21/branched_tube_y_2_35_certificate.json"
python -m devtools.benchlab.corridor_core_study y235 y235.json.gz --certificate "$Y235"
python -m devtools.benchlab.corridor_core_study unequal unequal.json.gz --certificate "$D/terminal-incidence-2026-12-21/unequal.proof.json"
python -m devtools.benchlab.corridor_core_study dogleg dogleg.json.gz
```

The other inputs are `y240`, `narrow` and `bend`.
Pass `--backend rust` to repeat the strict capture with a
qualified local clipping companion. Its build SHA-256 for this
run is `277930f7bfd12d4255ca863c30c0a73b752702615ed99e9d45ec64631c075c83`.

The dogleg certificate is shared with `moli-users` at
`/fast_data_2/MolI/topomt/local_data/benchlab/corridor-core-2026-12-21/dogleg.certificate.json`.
Its file SHA-256 is
`c5fbf150b3412557aeb83eab92036cb7087ff204d9f555a9d0c48a7e4685b5f4`.
The independent checked record digest is
`dfebea7f2843b37afd9ed0e7d17793a87048b81d3afb88b1605d792aa844dc71`.
Keep this certificate for the bent-arm extension under #179 and
review retention when that extension is evaluated.

The two captures produced identical archives on six cases. Each Y
replay took 103–109 s on Ixtlilton. Localizing from the approaches
took 17–19 s, arranging the four new cut alternatives took 40–44 s
and independent verification of those cuts took 31–33 s. Peak RSS
reached about 324,000 KiB. The straight lattice junctions localized
in about 1.5 s and complete replays with existing certificates
took 15–18 s. The dogleg certificate took 48 s to generate once.

| Replay | SHA-256 |
| --- | --- |
| [Y, 2.35 Å](../../docs/content/benchlab/synthetic/branched_tube_y/corridor_core_235_v1.json.gz) | `5b3edb482882c24286a6048ebc2cd9ac3f7b8e71fe93128166dc67ac77d222b0` |
| [Y, 2.40 Å](../../docs/content/benchlab/synthetic/branched_tube_y/corridor_core_240_v1.json.gz) | `43b9f780439674e31f17e08125d21643a0e9b6945e08276171fb7db775f72a26` |
| [Unequal fork](../../docs/content/benchlab/synthetic/unequal_arm_junction/corridor_core_v1.json.gz) | `8f8f524c3915d1f23d954692153c8c1ae374adfaab863b7bc582823a786fa35c` |
| [Narrowed fork](../../docs/content/benchlab/synthetic/junction_with_narrow_arm/corridor_core_v1.json.gz) | `8fffb592fe9c6cc1f984320ba29974ebc0bddf78655bcef7889bd4949bccf92b` |
| [Matched bend](../../docs/content/benchlab/synthetic/matched_lattice_bend/corridor_core_v1.json.gz) | `030299c8a33c6f1b3aef743e4e127a973c335482f7a3d85679acc57b7f3301b4` |
| [Dogleg](../../docs/content/benchlab/synthetic/unequal_arm_junction/corridor_core_dogleg_v1.json.gz) | `5b1e8f3cdc8dcb053acc659ea6e6da78915be0b4a913c57b19eedd2c92dc4b09` |

Rebuild the [Y figure](../../docs/content/benchlab/synthetic/branched_tube_y/corridor_core_235.png)
with `python -m devtools.benchlab.plot_corridor_core y235.json.gz y235.png`.
It reads the scored replay and the previously verified hop witness.
