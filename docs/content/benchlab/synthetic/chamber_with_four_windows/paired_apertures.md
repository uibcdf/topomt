# Can two apertures define different chamber extents?

The [ranked-window test](ranked_window.md) selected a window in
an extended bent arm. Here the arm repeats the local geometry at
7.5 and 17.5 Å. A matched control widens only the second aperture.
The [registered protocol](paired_apertures_protocol.md) keeps the
same selector, axis, sampling step and probe radius of 0.9375 Å.
Both apertures lead to the same exterior mouth.

## What the frozen selector sees

In the repeated arm, the two candidate windows have identical
area bounds, shoulder areas and local volume certificates.
Both pass the diameter-scale checks. The arm with the widened
second aperture has two supported windows with disjoint area
bounds. The ranking abstains in both variants.

| Station (Å) | Repeated area (Å²) | Repeated volume contrast (Å³) | Widened area (Å²) | Widened volume contrast (Å³) |
| ---: | ---: | ---: | ---: | ---: |
| 7.5 | 0.40598–0.42019 | +2.06873 | 0.40598–0.42019 | +2.06873 |
| 10 | 0.02441–0.02756 | overlaps zero | 0.02441–0.02756 | overlaps zero |
| 17.5 | 0.40598–0.42019 | +2.06873 | 0.64688–0.66566 | +2.46410 |
| 20 | 0.02441–0.02756 | −0.13582 | 0.02441–0.02756 | +0.02303 |

Area ranking requires every smaller competitor to be excluded.
The 10 Å section remains unresolved in both variants. Widening
the second aperture also changes the sign of the contrast at
the distal neck at 20 Å, whose own cross-section stays the same.
The expected unique selection in the widened control therefore
fails. The observations are specific to this rule and its one
probe-diameter measurement.
The [multiscale study](window_scales.md) repeats the comparison at
three lengths and transfers the rule to two reserved geometries.

## What Topography can report

For both variants, the four physical mouths keep the same
assignment at the two checked cuts. Python and Rust agree
on each partition, and the independent all-atom checker verifies
both cuts and their central volumes. The remote edit lies outside
the smaller central box and leaves that volume unchanged.

| Arm | Common volume (Å³) | Possible volume (Å³) | Disputed volume (Å³) |
| --- | ---: | ---: | ---: |
| Repeated apertures | 41.15334 | 52.69411 | 11.54077 |
| Widened remote aperture | 41.15334 | 53.42315 | 12.26981 |

From the parent Channel's feature ID,
`Topography.evaluate_feature_chamber` reports two distinct
extents and the common, possible and disputed volumes between
these supplied cuts. Those bounds agree with the independent
reference. This readback preserves the alternatives as measurements
on the Channel. The same mouth incidence is compatible with
different volumes assigned to the chamber.

## Reproduce the study

Freeze the predictions, then check each variant. Use the standalone
Rust library to compare both native backends.

```sh
python -m devtools.benchlab.paired_apertures predictions.json.gz
python -m devtools.benchlab.paired_apertures repeated.json.gz --verify predictions.json.gz --case repeated --rust-library "$dfn_clip"
python -m devtools.benchlab.paired_apertures widened.json.gz --verify predictions.json.gz --case widened_remote --rust-library "$dfn_clip"
```

{download}`Frozen predictions <paired_apertures_predictions_v1.json.gz>` ·
{download}`Checked repeated arm <paired_apertures_repeated_v1.json.gz>` ·
{download}`Checked widened arm <paired_apertures_widened_remote_v1.json.gz>`

[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[Chamber registration in TopoMT #38](https://git.uibcdf.org/MolI/topomt/issues/38)

```{toctree}
:hidden:

paired_apertures_protocol
window_scales
```
