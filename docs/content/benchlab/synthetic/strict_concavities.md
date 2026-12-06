# Checking concavities with DFND's strict graph

These controls follow the free space for a probe center from an independent
geometric certificate to the regions and openings DFND exposes in
`Topography`. Use `connectivity_policy='shared_faces'` with `min_size=0` to
inspect every region in the finite hull of the atomic centers.

| System | Probe (Å) | Independent free regions | Independent hull openings | Public DFND result |
| --- | ---: | ---: | ---: | --- |
| [Closed shell](closed_shell/index.md) | 0.05 | 1 | 13 | `Channel` with 13 `Mouth` children |
| Closed shell | 1.4 | 1 | 0 | `Void` |
| [Shell with an opening](shell_with_opening/index.md) | 1.4 | 1 | 1 | `Pocket` with one `Mouth` |
| Shell with an opening | 3.0 | 1 | 0 | `Void` |
| [Narrow tube](straight_tube_narrow_dense/index.md) | 1.4 | 1 | 2 | `Channel` with two `Mouth` children |
| Narrow tube | 2.5 | 0 | 0 | Empty |
| [Wide tube](straight_tube_wide_sparse/index.md) | 2.5 | 1 | 2 | `Channel` with two `Mouth` children |
| Wide tube | 5.0 | 0 | 0 | Empty |
| [Deep narrow well](deep_narrow_well/index.md) | 1.4 | 1 | 1 | `Pocket` with one `Mouth` |
| [Long pore through a slab](long_pore/index.md) | 1.4 | 1 | 2 | `Channel` with two `Mouth` children |
| [Argon lattice slab](flat_slab/index.md) | 1.4 | 25 | 0 | 25 `Void` features |
| Argon lattice slab | 2.2 | 0 | 0 | Empty |
| [Three-arm tube junction](branched_tube_y/index.md) | 1.4 | 7 | 9 | Three-mouth `Channel` and six `Pocket` features |
| Three-arm tube junction | 2.4 | 1 | 3 | Three-mouth `Channel` |
| [Catalog U-shaped cut](u_channel/index.md) | 1.4 | 2 | 1 | One `Pocket` and one `Void` |
| [Open U-shaped channel](open_u_channel/index.md) | 1.4 | 1 | 2 | `Channel` with two `Mouth` children on one plane |
| [Tapered tube](conical_channel/index.md) | 0.6 / 1.4 | 2 | 1 | One `Pocket` and one `Void` at each probe |
| Tapered tube | 2.4 | 1 | 1 | One `Pocket` |
| [Shell with mixed atomic radii](mixed_radii_shell/index.md) | 1.4 | 1 | 4 | One `Channel` with four `Mouth` children |
| Same shell centers, uniform radius | 1.4 | 1 | 1 | One `Pocket` with one `Mouth` |
| [Shell near an opening threshold](marginal_gate_sphere/index.md) | 1.4 | 1 | 2 | One `Channel` with two `Mouth` children |
| Shell near an opening threshold | 1.4492 | 2 | 2 | Two `Pocket` features with one `Mouth` each |
| Shell near an opening threshold | 1.4493 | 1 | 1 | One `Pocket` with one `Mouth` |
| [Corner cavity](edge_cavity/index.md) | 1.1 | 1 | 1 | One `Pocket` with one `Mouth` on three hull faces |
| Corner cavity | 1.4 | 1 | 1 | One `Pocket` with one `Mouth` on one hull face |
| [Toroidal cavity control](toroidal_void/index.md) | 0.53 | 89 | 0 | 89 `Void` features. The reference proves a loop in one region |
| Toroidal cavity control | 1.4 | 12 | 0 | 12 `Void` features. A covered half-plane blocks winding around the axis |
| [Bent tube](curved_tube_120/index.md) | 1.4 | 2 | 3 | One two-mouth `Channel` and one `Pocket` |
| Bent tube | 3.0 | 7 | 2 | Two `Pocket` features and five `Void` features |
| [Parallel plates](parallel_plates/index.md) | 0.3 | 3 | 65 | One 63-mouth `Channel` and two `Pocket` features |
| Parallel plates | 1.4 | 21 | 0 | 21 `Void` features |
| [Flattened cavity](oblate_void/index.md) | 1.4 | 2 | 0 | Two `Void` features |
| Flattened cavity | 2.2 | 0 | 0 | Empty, with the complete dry graph |
| [Cryptic chamber](flask_cryptic/index.md) | 1.0 | 2 | 2 | Two `Pocket` features |
| Cryptic chamber | 1.4 | 2 | 0 | Two `Void` features |
| [Percolating cavities](swiss_cheese_percolating/index.md) | 1.4 | 1 | 92 | One 92-mouth `Channel` containing all 27 nominal chamber centers |
| Percolating cavities | 2.2 | 1 | 6 | One six-mouth `Channel` containing the same 27 centers |
| [Argon cube](argon_cube/index.md) | 1.3 / 1.4 / 1.4005 | 1 | 0 | One `Void` at each probe |
| Argon cube | 1.4006 | 0 | 0 | Empty, with all six tetrahedra retained in the dry graph |
| [Asymmetric dumbbell](asymmetric_dumbbell/index.md) | 1.4 | 1 | 0 | One `Void` with a path between the unequal chambers |
| Asymmetric dumbbell | 2.2 | 2 | 0 | Two `Void` features containing separate chamber centers |
| [Shell with unequal openings](two_openings_pinhole/index.md) | 1.0 | 1 | 2 | One `Channel` with two `Mouth` children, one off axis near the small cap |
| Shell with unequal openings | 1.4 | 1 | 1 | One `Pocket` with a `Mouth` near the large cap |
| [Cavity with a solid island](void_with_island/index.md) | 1.4 / 2.2 | 1 | 0 | One `Void` at each probe, with a certified detour at 1.4 Å |
| [Surface groove](surface_groove/index.md) | 1.4 / 2.2 | 1 | 1 | One `Pocket` with longitudinal passage and one upper `Mouth` |
| [Very narrow tube](pathological_thin_tube_r25/index.md) | 0.4 | 1 | 3 | One `Channel` with two end mouths and one lateral mouth |
| Very narrow tube | 0.5 | 1 | 2 | One `Channel` reaching both ends through an off-axis route |
| Very narrow tube | 0.7 | 5 | 0 | Five `Void` features |
| Very narrow tube | 1.4 | 0 | 0 | Empty, with all 113 tetrahedra in the dry graph |
| [Gap between two solid balls](pathological_two_balls/index.md) | 1.4 / 3.8 | 1 | 1 | One `Pocket` on the joint hull, with one `Mouth` spanning 17 planes |
| [Shallow blind well](blind_well_d6_r6/index.md) | 1.4 | 1 | 1 | One `Pocket` connected to the 6.4 Å axial point |
| Shallow blind well | 2.2 | 2 | 2 | Two `Pocket` features with separate openings |
| [Shell with uneven wall sampling](pathological_patchy_sphere/index.md) | 1.4 | 1 | 7 | One `Channel` with seven `Mouth` children |
| Shell with uneven wall sampling | 2.2 | 1 | 4 | One `Channel` after four closures and one opening split |
| [Concentric shells](nested_spheres/index.md) | 1.4 | 2 | 0 | A core `Void` and a separate intershell `Void` |
| Concentric shells | 2.2 | 70 | 0 | One core `Void` and 69 enclosed descendants of the intershell region |
| [Solid ball control](solid_ball_control/index.md) | 1.0 | 27 | 1 | 26 `Void` features and one `Pocket` |
| Solid ball control | 1.4 | 0 | 0 | Empty, with all 240 tetrahedra in the dry graph |
| [Rough surface and lattice interstices](rough_surface/index.md) | 1.4 | 36 | 8 | 28 `Void` and eight `Pocket` features |
| Rough surface and lattice interstices | 2.2 | 0 | 0 | Empty, with all 237 tetrahedra in the dry graph |
| [Two hollow spheres across a gap](two_voids_gap14/index.md) | 1.4 / 2.2 | 3 | 1 | Two `Void` features and a separate `Pocket` in the gap |
| [Three-block junction](three_body_junction/index.md) | 1.4 | 2 | 11 | A ten-mouth `Channel` through the center and a separate `Pocket` |
| Three-block junction | 2.2 | 3 | 3 | Three `Pocket` features, with one upper opening in the center region |
| [Helical tube](helical_tube/index.md) | 1.4 | 1 | 2 | One `Channel` with two end mouths and a certified shortcut |
| Helical tube | 2.2 | 3 | 3 | One end-to-end `Channel`, one `Pocket` from an upper-opening split and one `Void` |
| [Thin tube, 2.0 Å nominal radius](pathological_thin_tube_r20/index.md) | 0.05 | 3 | 21 | Three `Channel` features with eight, eight and five mouths |
| Thin tube, 2.0 Å nominal radius | 0.4 | 5 | 0 | Five `Void` features |
| Thin tube, 2.0 Å nominal radius | 0.7 / 1.4 | 0 | 0 | Empty, with all 79 full-dimensional tetrahedra in the dry graph |
| [Thin tube, 3.0 Å nominal radius](pathological_thin_tube_r30/index.md) | 0.4 / 0.7 | 1 | 2 | One `Channel` with a straight end-to-end path |
| Thin tube, 3.0 Å nominal radius | 1.4 | 3 | 0 | Three `Void` features |
| [Thin tube, 3.5 Å nominal radius](thin_tube_r35/index.md) | 0.4 | 1 | 4 | One `Channel` with two end and two side mouths |
| Thin tube, 3.5 Å nominal radius | 0.7 / 1.4 | 1 | 2 | One `Channel` reaching both ends |
| Thin tube, 3.5 Å nominal radius | 1.7 | 4 | 0 | Four `Void` features |
| [Regular lattice](pathological_perfect_cube/index.md) | 0.4 | 1 | 49 | One `Percolating` with zero promoted mouths |
| [Displaced lattice](pathological_jittered_cube/index.md) | 0.4 | 1 | 49 | One `Channel` with 49 mouths |
| Regular and displaced lattices | 1.4 | 1 | 1 | One `Pocket` and one mouth in each model |

Each positive control retains the same region in the strict graph and its
public feature. Each `Mouth` has one parent and retains the face patches that
form its opening. In the exclusion controls, the wet result is empty
and the dry graph retains every solid tetrahedron.

At 0.4 Å, each of the 48 sampled-face windows has its own opening on both
lattices. The exposed sides share the additional opening. The public class
changes when the displaced geometry introduces 19 nonpermeable boundary
carrier faces. The regular lattice has zero such faces and retains its
49 openings in the strict graph. The catalog promotes zero `Mouth` children
for that `Percolating` feature.

The closed shell and its cap-deleted variant use the same 1.4 Å probe. The
change from `Void` to `Pocket` follows a new opening on the face supported by
parent atom IDs 6, 7 and 8. On the two tubes, the independently checked
passages connect opposite ends. The thirteen openings of the small-probe
shell also belong to the `Channel` family under the current topological
rule. Shape descriptors and continuous paths between particular positions
have their own geometric evidence.
[Classification rules](../../dfnd/classification.md) ·
[Independent tube passages](tube_reference_comparison.md)

## Exact receiving and robustness

The tube controls use the already certified models with the radii assigned
by MolSysMT. On the shells, the assigned carbon radius is one binary64 step
larger than the supplied radius in the archived reference. Both models have
equal radii across their atoms, so increasing them equally preserves the
power-cell geometry. Availability can only shrink. The checks verify exact
clearance for every originally free vertex and edge of the archived checked
skeleton. Their survival preserves the region and hull-opening partitions
for the received radii.

A proper rotation of the opened shell, implemented with axis permutations
and sign changes, preserves the `Pocket` and the source face of its `Mouth`.
Reversing the input rows of the [dumbbell](dumbbell/index.md) at 1.4 Å keeps
the identity of its atoms. Its three independently certified representatives
still belong to three distinct DFND regions, an enclosed one and two with
one opening each. This check uses the original supplied radii directly.

These cases qualify the listed classifications and ownership on their
declared finite supports. Probe-center volumes, aperture areas and explicit
centerlines require comparisons for those observables. The
[reference report](reference_validator_report.md) keeps the certified volume
evidence for each original model.

From the checkout root, replay the panel with pytest.

```bash
python -m pytest tests/test_benchlab_strict_concavities.py \
  tests/test_benchlab_axial_concavities.py tests/test_benchlab_catalog_topology.py
```
