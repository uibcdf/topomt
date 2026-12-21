# A separating wall that leans with height

We tilt the [displaced overhang column](displaced_separator.md)
by moving its four centers in x in proportion to their heights.
The hull, the probe radius and the two basin witnesses are the
same for both leans. We supply the inclined plane so we can
check how a line opening on that plane relates to passage
through the whole horizontal section.

| Lean from vertical | What happens on the supplied plane |
| --- | --- |
| 7.13° | A closed band runs from 2.984915 Å to 3.042000 Å. The opening that ends this band is on the northern side. |
| 14.04° | The southern gap opens before the northern gap closes. The sweep finds no closed band between these openings. |

At **2.929688 Å**, both planes contain a gap. In each native
horizontal section the gap belongs to the western basin's
region, while the eastern witness occupies a separate region.
Independent thin-slab certificates also separate the two
witnesses. A gap along the plane is therefore a candidate for
passage whose basin incidence must be checked in the full section.

The original plan predicted that the gentler wall would still
be closed at the third registered height of 3.046875 Å. In the
observed model, the northern gap has already reopened. DFND and
the independent reference both find a passage at that height.
They agree on both models at the five registered heights and
the two additional diagnostic heights.

{download}`Input settings <inclined_overhang_input_v1.json>` ·
{download}`Independent reference <inclined_overhang_reference_v1.json.gz>` ·
{download}`Recorded observations <inclined_overhang_observations_v1.json.gz>` ·
[Registered protocol](inclined_overhang_protocol.md).

## Recovering the planes from the wall

In the follow-up search we supply the basin witnesses and height
window. Pairs of wall atoms at different heights propose the
inclination and position within the plane family `x + s z = c`.
The atoms supporting each candidate must cover the full transverse
line at the lowest height. The search then checks which gaps have
the same sectional region as both witnesses.

| Column | Inferred `s` | Inferred `c` (Å) | Verified planes / proposed |
| --- | ---: | ---: | ---: |
| Gentler lean | 1/8 | 0.9375 | 1 / 5 |
| Steeper lean | 1/4 | 0.9375 | 1 / 5 |
| Reserved opposite lean | −1/8 | 1.25 | 1 / 5 |
| Vertical control | 0 | 0.9375 | 1 / 5 |
| [Yawed control](oblique_separator.md) | — | — | 0 / 8 |

The reserved case reverses the lean and changes the wall position.
The inferred plane matches the geometry and the native sections
agree with the independent reference at all five registered
heights. The steeper and reserved columns each have a band
with a gap belonging to just one basin. The search records that
gap separately from the gaps that link the basins. The yawed
control lies outside the tested family and retains its finite
interior route.

{download}`Reserved input <inclined_selector_input_v1.json>` ·
{download}`Independent reserved reference <inclined_selector_reference_v1.json.gz>` ·
{download}`Recorded search <inclined_selector_observations_v1.json.gz>` ·
[Search protocol](inclined_selector_protocol.md).

```{toctree}
:hidden:

inclined_overhang_protocol
inclined_selector_protocol
```
