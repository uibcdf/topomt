# Rank candidate windows in an extended bent arm

The [moved-window study](relocated_window.md) retained two
compatible cuts. Here we test a rule chosen from that result
on a new arm with a longer leg, an interior collar and a distal
neck. At a probe radius of 0.9375 Å, the [registered protocol](ranked_window_protocol.md)
chooses a section only when the diameter-scale checks support it
and its area is demonstrably smaller than every compatible
alternative. Overlapping area bounds preserve uncertainty.

| East station (Å) | Free section area (Å²) | Inward minus outward volume (Å³) | Diameter-scale decision |
| ---: | ---: | ---: | --- |
| 2.5 | 4.06256–4.11530 | +1.23481 | Supported |
| 5 | 1.79691–1.83554 | +3.26741 | Supported |
| 7.5 | 0.40598–0.42019 | +2.06873 | Supported |
| 10 | 0.02441–0.02756 | −0.13582 | Excluded |

The absolute minimum area lies at the downstream neck at 10 Å.
The largest volume contrast lies at the collar at 5 Å. Ranking
the supported sections against the compatible alternatives
selects 7.5 Å. The uniform tube gives overlapping area bounds
and an unresolved volume contrast at every compatible station.
The rule abstains on that control.

## Check the selected chamber against the reference

Both DFND backends and the independent checker agree on the
four partitions. Every cut leaves one central piece and four
arms with their original mouths. The frozen selector recovers
the reference chamber of 41.15334 Å³.

| East cut (Å) | Central volume (Å³) | Missed volume (Å³) | Extra volume (Å³) |
| ---: | ---: | ---: | ---: |
| 2.5 | 25.89830 | 15.25504 | 0 |
| 5 | 36.59998 | 4.55337 | 0 |
| 7.5 | 41.15334 | 0 | 0 |
| 10 | 42.37036 | 0 | 1.21702 |

The geometry query can describe each cut and its ownership even
when it cannot choose between cuts. Here the frozen ranking gives
a unique choice on the supplied straight leg of the bent arm.
Automatic registration of a general nonaxial chamber still
requires transfer to different layouts and checks on ambiguous
multi-window parents.
The [paired-aperture control](paired_apertures.md) tests that scope
with two cuts on the same arm.

## Reproduce the study

Generate the predictions and save them before checking the
geometry. Pass the standalone Rust library to compare both DFND
backends with the independent all-atom reference.

```sh
python -m devtools.benchlab.ranked_window predictions.json.gz
python -m devtools.benchlab.ranked_window checks.json.gz --verify predictions.json.gz --rust-library "$dfn_clip"
```

{download}`Frozen predictions <ranked_window_predictions_v1.json.gz>` ·
{download}`Checked cuts <ranked_window_checks_v1.json.gz>`

[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[Chamber registration scope in TopoMT #38](https://git.uibcdf.org/MolI/topomt/issues/38)

```{toctree}
:hidden:

ranked_window_protocol
paired_apertures
```
