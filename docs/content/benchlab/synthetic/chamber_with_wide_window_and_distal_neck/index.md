# A wide chamber window before a tight distal neck

In this variation of the [separated-neck channel](../chamber_with_serial_necks/index.md),
the four cardinal atoms around the east window at 2.5 Å have radii of
1.171875 Å. Their centers stay fixed. The normal intermediate section
at 5 Å and the tighter distal neck at 7.5 Å are preserved. The model
tests whether a probe radius chosen from another arm can locate the
east window when that window is unusually wide.

The [registered cuts](protocol.md) follow fixed witnesses between
constrictions as the probe grows. A qualified blocking plane is fully
covered and has a preceding witness in the center component. If the
following witness still fits in a separate component, the result
demonstrates a split between occupied spaces. If the following witness
is excluded, the plane is still blocked and there is no evidence from
that witness for an occupied space on the far side.

At the open probe of 0.9375 Å, the all-atom reference checks paths
to all four mouths and four distinct windows in the central box. The
strict Python DFN finds 63 local regions in one four-mouth component.
`Topography` registers one `Channel` and its four `Mouth` children.

## The eastern boundary changes as the probe grows

Each entry is the location in Å of the blocked plane facing the
center component. A dash denotes a cut outside the registered test
schedule. The comparison uses the position intervals of the refined
constrictions.

| East arm | Reference window | First sampled loss of mouth access | Lateral cut | Late cut |
| --- | ---: | ---: | ---: | ---: |
| Separated necks | 2.5 | 7.5 | 2.5 | — |
| Nearby tight neck | 2.5 | 4.21875 | 2.5 | — |
| Moved neck | 5.0 | 5.0 | 5.0 | 2.5 |
| Two internal constrictions | 7.5 | 7.5 | 7.5 | — |
| Wide window and distal neck | 2.5 | 7.5 | 5.0 | 2.5 |

The first sampled loss of the mouth anchor identifies the reference
window in two of five systems. The lateral cut, just above the
unchanged west window's contact radius, identifies four. In the
nearby-neck case it detects the blocked window at 2.5 Å. The next
witness is excluded, so that observation supplies weaker evidence
for a separation of two occupied spaces.
The [subsequent span-volume check](../chamber_with_laterally_offset_window/index.md#a-span-retains-free-volume-after-its-witness-is-excluded)
certifies a small sealed component in that same span despite the
loss of its fixed witness.

The wide-window control shows why the lateral scale can fail. Its
east window at 2.5 Å remains open at the lateral cut, and an exact
axis path reaches past it. The center has already lost the east
mouth. The first fully covered section facing the center is the
regular section at 5 Å. At the late cut the true east window closes.
At that same late radius the moved-neck control selects 2.5 Å, an
internal restriction in its chamber.

For the widened east arm, independent contact checks give **1.328125 Å**
at the window, **1.25 Å** at the intermediate section and **1.09375 Å**
at the distal neck. These checks explain why losing access to the
mouth precedes closure of the window. The three radii sample the
sequence; they leave thresholds between those samples unresolved in
the general case. Use the witness access and section areas together
to test additional window evidence. [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

The native and independent cuts agree on the component opening
counts and on whether each fixed witness still fits and shares the
center's component. The full-plane coverage and the fixed witness
positions are part of the archived comparison.

[Inspect the radius cuts in Jupyter](inspect.ipynb).
{download}`Exact model <model_v1.json>` ·
{download}`Native cuts and exact plane checks <predictions_v1.json.gz>` ·
{download}`Independent topology and window scores <evaluation_v1.json.gz>`

Re-run the two stages from the repository root.

```sh
python -m devtools.benchlab.chamber_radius_boundaries predictions.json.gz
python -m devtools.benchlab.chamber_radius_boundaries evaluation.json.gz --evaluate predictions.json.gz
```

```{toctree}
:hidden:

protocol
inspect
```
