# Move the window and tighten a different neck

In the [first bent-arm experiment](nonaxial_window_selection.md),
boxes one probe diameter long gave opposite volume contrasts at
the window and the distal neck. This matched test fixes that
length before measuring a new pair. The chamber window is moved
from 2.5 to 5 Å, and the arm turns north at 10 Å. The tight-neck
variant enlarges four atoms at 7.5 Å. Their expanded spheres
stay outside the registered chamber.

## Can the diameter-scale rule choose the moved window?

At a fixed probe radius of 0.9375 Å, compare each section with
its short-range shoulders. Also compare the connected volumes
in equal boxes that extend one probe diameter on either side.
The [registered protocol](relocated_window_protocol.md) requires
a local minimum and a positive inward-minus-outward volume.
A choice requires the exclusion of every other station.

| East station (Å) | Volume contrast with the original neck (Å³) | Volume contrast with the tighter neck (Å³) | Outcome in both variants |
| --- | ---: | ---: | --- |
| 2.5, former window | +3.83232 | +3.83232 | Compatible |
| 5, moved window | +1.94981 | +2.73863 | Compatible |
| 7.5, distal neck | −0.40626 | −0.13582 | Excluded |

The diameter-scale contrast excludes the distal neck in both
variants and retains the moved window. It also supports the
former window. The selector therefore abstains. The uniform
tube also gives no selection.

On the tighter variant, the smallest section alone chooses
7.5 Å, whereas the largest volume difference would choose
2.5 Å. Among the two compatible cuts, the 5 Å section is the
smaller one. That comparison is an observation from this pair.
The [extended bent arm](ranked_window.md) tests it as a separate
selection rule on a reserved case.

## What changes when we choose a different cut?

The independent validator checked three cuts in each variant.
All six retained the four original mouths on their respective
arms when cut, with a connected central piece. Both native
backends agreed with the checked partition and volume bounds.
The reference chamber measured 32.62512 Å³ in both variants.

| East cut (Å) | Volume missed from the reference (Å³) | Extra volume with the original neck (Å³) | Extra volume with the tighter neck (Å³) |
| --- | ---: | ---: | ---: |
| 2.5, former window | 6.72682 | 0 | 0 |
| 5, moved window | 0 | 0 | 0 |
| 7.5, distal neck | 0 | 2.28980 | 1.21702 |

The former cut would lose 20.62% of the chamber despite
preserving its four connections. The tighter distal neck
changes the inward–outward contrast at 5 Å while the
independently defined chamber retains the same volume.
Together these checks show why the rule's abstention matters
for assigning a chamber boundary.

## Reproduce the comparison

Freeze the predictions before verifying the original mouths,
cut supports and volume bounds. Pass a standalone Rust library
to compare the two native DFND paths.

```sh
python -m devtools.benchlab.relocated_window predictions.json.gz
python -m devtools.benchlab.relocated_window checks.json.gz --verify predictions.json.gz --rust-library "$dfn_clip"
```

{download}`Frozen predictions <relocated_window_predictions_v1.json.gz>` ·
{download}`Verified cuts <relocated_window_checks_v1.json.gz>`

[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[Chamber registration scope in TopoMT #38](https://git.uibcdf.org/MolI/topomt/issues/38)

```{toctree}
:hidden:

relocated_window_protocol
ranked_window
```
