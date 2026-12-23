# How the open volume changes with probe size

At 1.4 Å the surface groove and the shallow well each give one
`Pocket` with one `Mouth` in strict DFND. Follow the original volume in
both systems as the probe grows. A center position that still fits
belongs to an open or enclosed descendant of the same starting pocket.
Positions lost to atom overlap count towards the lost-fit fraction.

## The well splits while the groove keeps one mouth

At 1.8 Å the well still has one opening. By 2.2 Å it has two open
descendants that retain **2.44%** of the starting volume between them.
Each has its own opening. The two boundary witnesses at 2.2 Å
both belong to the same opening at 1.8 Å, which in turn descends
from the original mouth at 1.4 Å. The change in connectivity
is bracketed by the 1.8 and 2.2 Å cuts. These samples leave the
precise split radius and the order of interior and boundary
separation open. The groove has one opening in all three cuts and retains
**38.30%** of its starting center volume at 2.2 Å.

| System | Probe radius | Open center volume | Starting volume still open | Lost fit | Openings |
| --- | ---: | ---: | ---: | ---: | ---: |
| Surface groove | 1.4 Å | 240.4504 Å³ | 100% | 0% | 1 |
| Surface groove | 1.8 Å | 155.0966 Å³ | 64.50% | 35.50% | 1 |
| Surface groove | 2.2 Å | 92.0923 Å³ | 38.30% | 61.70% | 1 |
| Shallow well | 1.4 Å | 58.4199 Å³ | 100% | 0% | 1 |
| Shallow well | 1.8 Å | 19.6027 Å³ | 33.55% | 66.45% | 1 |
| Shallow well | 2.2 Å | 1.4258 Å³ | 2.44% | 97.56% | 2 |

All percentages use the volume at 1.4 Å of the same system.
The enclosed fraction is exactly zero in all six cuts.

```{figure} open_volume_by_probe.svg
:alt: Open probe-center volume in cubic angstroms and as a percentage of the starting volume at 1.4, 1.8 and 2.2 angstroms for the surface groove and shallow well.

The two panels show the same observations in absolute and relative units.
Each marker represents a sampled radius. The numerical bounds are smaller
than the plotted markers.
```

## Compare with a pocket that closes

The [whole-hull escape proof](../blind_well_d6_r6/escape.md#what-about-radii-between-the-observations)
also applies between cuts. From 1.4 Å upwards, every fitting center
in either fixed hull can reach the exterior. The two models have
uniform atomic radii. The bound concerns escape along any path. The
[local wall and exit study](../local_exits_and_walls.md) asks a
different question about straight paths along given directions.

In the [collared well](../matched_well_collar/volume_partition.md)
a larger probe retains some of the original center volume, but the
mouth closes and the surviving positions belong to a `Void`. Together
the cases show how the same starting label can lead to different
outcomes. To refine shape within the open depressions, also measure
the [extent and orientation of the opening](opening_shape.md).

## Replay the measurements

Each cut uses `Topography.get_center_volume_balance()` and an
independent all-atom topology and volume certificate. The radius tree
locates every later region witness in its original support. The
independent checker also locates the opening witnesses exactly on
the hull in both adjacent cuts. Their boundary-patch ancestry
identifies which physical openings split even when local public IDs
are reused.

Download the {download}`surface groove observations <surface_groove_open_volume_v1.json.gz>`
and the {download}`shallow well observations <blind_well_d6_r6_open_volume_v1.json.gz>`.

The [registered protocol](open_volume_protocol.md) fixes the input,
scopes and tolerances. To rerun with the Python clipping backend, give the
output an unused scratch path. Add `--rust-library /path/to/lib_dfn_clip.so`
to compare both strict clipping backends against the same references.
The power cell geometry is shared across the uniform-radius cuts. Every
new probe has its own free-space partition and checked volume. Use
`--starting-certificate` with the original 1.4 Å proof to reuse a
proposal. The verifier checks its correspondence with the frozen input.
The reference integrates the whole hull from atom-centered power cells.
The public balance integrates the same free set on the DFND carriers.

```bash
python -m devtools.benchlab.open_depression_volume surface_groove groove.json.gz
python -m devtools.benchlab.open_depression_volume blind_well_d6_r6 well.json.gz
python -m devtools.benchlab.plot_open_depression_volume groove.json.gz well.json.gz open_volume.svg
```

```{toctree}
:hidden:

open_volume_protocol
```
