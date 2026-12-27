# Does the inward volume contrast persist across scales?

The [paired-aperture study](paired_apertures.md) found that
widening a remote window changed the sign of the volume contrast
at a nearby neck. This [reserved comparison](window_scales_protocol.md)
measures connected volume on either side of each station at
half, one and two probe diameters. The last two lengths determine
persistence. Half a diameter shows whether the asymmetry is
already visible immediately next to the section. The ranking
still compares area bounds among the compatible sections.

## Development cases

At 10 Å in the original paired arms, the two local atom-and-box
models are identical at the required scales. The equal volumes
exclude that narrow competitor. At 20 Å in the widened arm the
one-diameter contrast is positive, but the two-diameter sleeve
would run beyond the first leg. That competitor remains unresolved
and the widened arm still gives no selection. A longer sleeve
can also reach another minimum. The archive records those
crossings alongside the signed observation.

## Frozen results on the reserved arms

The single-window fixture has a construction window at 10 Å.
The repeated fixture adds an aperture of the same area at 20 Å.
Both use a longer first leg than the development cases.

| Station | Inward minus outward at one diameter (Å³) | At two diameters (Å³) | Interpretation |
| --- | ---: | ---: | --- |
| 5 Å, interior cut in both arms | +0.66990 | +5.20926 | Supported, with the same area bounds as the 10 Å window |
| 10 Å, window in both arms | +2.06873 | +6.49910 | Supported |
| 12.5 Å, neighboring neck in both arms | 0 by symmetry | Overlaps zero | Excluded |
| 20 Å, second aperture in the repeated arm | +2.06873 | +6.49910 | Supported |

The rule abstains on the repeated fixture as expected. It also
abstains on the single-window fixture. The interior cut still
ties the construction window in area and satisfies the required
positive contrasts. Persistence at these two lengths is therefore
insufficient to identify the unique construction window on this
panel.

## Check the spatial consequences

The public joint partitions agree in Python and Rust. The
independent checker recovers the same four mouth assignments and
central volume bounds in every checked cut. After freezing the
ranking, we also verify the unanticipated 5 Å alternative in
both fixtures.

| East cut (Å) | Fixture | Checked chamber volume (Å³) | Difference from the construction box (Å³) |
| ---: | --- | ---: | ---: |
| 5 | Both | 32.62512 | 9.10673 missed |
| 10 | Both | 41.73186 | 0 |
| 12.5 | Single window | 42.94888 | 1.21702 extra |
| 20 | Repeated window | 53.27263 | 11.54077 extra |

The choice of the 5 Å alternative would omit about 21.8% of the
reference chamber while preserving its four outlets. All of these
measurements describe cuts on the captured Channel. An automatic
Chamber registration needs additional evidence about which
supported cut defines its boundary.

The [next experiment](window_transition.md) checks whether the
passage continues to narrow after each candidate section.

## Save and repeat a public evaluation

On the [paired-aperture control](paired_apertures.md), the
[saved evaluation example](../../../user/reading_topography.md#save-the-chamber-evaluation-with-its-capture)
round-trips the Channel and both extents in the same Python
environment. The replay uses saved numeric section coordinates
to reconstruct quantities with the active unit registry. The
original source and support keys, mouth assignments and common,
possible and disputed volumes survive in the public readback.

## Reproduce the study

First save the profiles and decisions, then verify the cuts
against the independent all-atom reference. Give the verifier a
standalone Rust library to compare both strict DFND backends.

```sh
python -m devtools.benchlab.window_scales predictions.json.gz
python -m devtools.benchlab.window_scales single.json.gz --verify predictions.json.gz --case single_window --rust-library "$dfn_clip"
python -m devtools.benchlab.window_scales repeated.json.gz --verify predictions.json.gz --case repeated_window --rust-library "$dfn_clip"
```

{download}`Frozen multiscale predictions <window_scales_predictions_v1.json.gz>` ·
{download}`Checked single-window arm <window_scales_single_window_v1.json.gz>` ·
{download}`Checked repeated-window arm <window_scales_repeated_window_v1.json.gz>`

[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[Chamber registration in TopoMT #38](https://git.uibcdf.org/MolI/topomt/issues/38)

```{toctree}
:hidden:

window_scales_protocol
window_transition
```
