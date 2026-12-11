# A chamber with asymmetric necks

The west arm of this four-mouth channel starts with a widened section
and then bends slightly through an offset window at 5 Å from the
center. The east arm keeps the two necks of the
[serial-neck case](../chamber_with_serial_necks/index.md), with the
chamber window at 2.5 Å and a tighter neck at 7.5 Å. Three wall atoms
of unequal radii widen the first west section. At the next west section,
the eight atoms surrounding the aperture move 0.234375 Å toward positive y.
There are 108 atoms, with the same source identities as the serial-neck case.

## A wider cut can fit almost the same probe

The [registered study](protocol.md) finds the sampled minima of the
maximum fitting probe radius along each arm. It then compares their
accessible areas for a fixed probe radius of 0.9375 Å. If one minimum
has more than twice the area of the next, the rule skips the wider
section. Each area is bounded by exact whole-tile free and covered
decisions. The rule keeps ambiguity when the area bounds straddle its
threshold.

| Arm and distance in the reserved case | Accessible area (Å²) | Interpretation |
| --- | ---: | --- |
| West, 2.5 Å | 1.639–1.679 | First clearance minimum, inside the enlargement |
| West, 5.0 Å | 0.405–0.421 | Predicted chamber window after the area comparison |
| East, 2.5 Å | 0.405–0.421 | Predicted chamber window |
| East, 5.0 Å | 0.405–0.421 | The next section has similar area |
| East, 7.5 Å | 0.097–0.105 | Tightest east neck |

The displayed area bounds are rounded. The archive preserves the exact
endpoints. Each sampled square has one connected free piece. The area
extends over that square and the independent three-dimensional check
determines which apertures belong to the chamber and its hull component.

Across the four controls and the reserved geometry, the first radius
minimum recovers 18 of the 20 reference planes. The area rule recovers
20. It moves the boundary along the east arm in the displaced-neck
control and along the west arm in the reserved case. Ten arms have a
single resolved radius minimum and require no area comparison. The
factor of two was chosen on the controls. The result applies to supplied
arm directions in this family at the tested probe radius.

The [adjacent-neck challenge](../chamber_with_adjacent_necks/index.md)
tests what happens when the next constriction is unusually tight and
when the sampling stations fall between the neck planes.

## Independent geometry and native support

Exact paths reach all four mouths from the center, including the route
through the offset west window. The independent verifier finds one
connected region with four exterior mouths in the full hull and one
connected chamber with four windows in the registered box. The box
contains about 24.428164 Å³ of accessible probe-center volume.

The strict Python backend finds 64 local regions in the same connected
component. `Topography` registers one `Channel` with four `Mouth`
children. The independent regional partition identifies a connected union
of 26 regions with no missed chamber volume and at most 10⁻¹² Å³ of
excess volume within the verified interval. Region assignment uses the
reference box in this comparison. The result measures the accuracy
available when the boundary is known.

[Inspect the radius and area profiles in Jupyter](inspect.ipynb).
{download}`Exact model <model_v1.json>` ·
{download}`Area controls <controls_v1.json.gz>` ·
{download}`Frozen predictions <predictions_v1.json.gz>` ·
{download}`Independent reference and boundary scores <reference_v1.json.gz>`

Re-run the comparison from the repository root.

```sh
python -m devtools.benchlab.chamber_boundary_area controls.json.gz
python -m devtools.benchlab.asymmetric_chamber predictions.json.gz --controls controls.json.gz
python -m devtools.benchlab.asymmetric_chamber reference.json.gz --reference predictions.json.gz
```

```{toctree}
:hidden:

protocol
inspect
```
