# A chamber window and a narrower neck in a bent arm

The four-window chamber has one arm that travels east and then
turns north. In the new control we enlarge four atoms at 5 Å on
that arm. The original east window is at 2.5 Å. At the fixed
probe radius of 0.9375 Å, the independent checker confirms that
the changed expanded spheres stay clear of the reference chamber.
The probe can follow all four routes to their mouths. A straight
chord through the bent arm collides.

## What the local measurements can distinguish

At each sampled position, compare the section area with the areas
on either side. Also compare the connected volumes in two equal
boxes, one pointing toward the center and the other toward the
mouth. The [protocol](nonaxial_window_selection_protocol.md) requires
a strict local minimum and a larger inward volume at both lengths.
The construction labels enter only after these decisions.

| Control | Minimum-area positions (Å) | Positions compatible with both tests (Å) | Decision |
| --- | --- | --- | --- |
| Near elbow | 2.5 | 2.5 | Volume contrast unresolved |
| Bent arm with a tighter distal neck | 5.0 | 2.5 and 5.0 | Two alternatives |
| Uniform tube | 2.5, 5.0 and 7.5 | 2.5, 5.0 and 7.5 | Several alternatives |

On the held-out arm the square section at 2.5 Å has an accessible
area of 0.4059–0.4202 Å². At the distal neck it is 0.0244–0.0276 Å².
The bounds reliably identify the tighter neck. Both stations have
a local minimum at the two measured scales. At those scales the
connected-volume differences include zero, so the criterion leaves
both alternatives open.

## What changes when the cut moves

Block the other three windows and compare the two east cuts.
Python and Rust agree on both partitions. The independent reference
confirms a connected central piece with four portals, each leading
to its own original mouth. The central piece contains zero
original mouths.

| East cut (Å) | Central volume (Å³) | Excess over the reference chamber (Å³) |
| --- | ---: | ---: |
| 2.5 | 16.55509 | 0 |
| 5.0 | 17.77211 | 1.21702 |

Moving the cut from the window to the narrower neck adds 7.35%
of the reference volume while preserving all four mouth
assignments. The intersection of the two tested extents is the
2.5 Å chamber. Their union includes the extra section of arm.

## Looking farther along the arm

At half a probe radius the reference window in the near elbow and
the ring at 2.5 Å in the uniform tube give identical local models
after each box is reflected into the same frame. The two short
boxes therefore contain the same geometry in these examples,
even though one ring is a chamber window and the other is in a
tube.

After scoring the frozen rule, we measured the inward minus
outward volume using boxes one probe diameter long on each side.

| Control | Station (Å) | Inward minus outward volume (Å³) |
| --- | ---: | ---: |
| Near elbow | 2.5 | +1.57708 |
| Bent arm with a tighter distal neck | 2.5 | +2.77215 |
| Bent arm with a tighter distal neck | 5.0 | −0.13582 |
| Uniform tube | 2.5, 5.0 and 7.5 | Bounds include zero |

At this length the two cuts in the held-out arm give opposite
signs. This is an exploratory observation made after the frozen
comparison. A new geometry with a relocated window and a
competing neck can test whether it predicts a boundary.

The [matched moved-window study](relocated_window.md) fixes that
length in advance and compares the former window, the relocated
window and the competing distal neck.

## Reproduce the comparison

Freeze predictions before running the score and independent
geometry checks. To compare the two native paths, pass a standalone
DFND Rust library to the verification command.

```sh
python -m devtools.benchlab.nonaxial_window_selection predictions.json.gz
python -m devtools.benchlab.nonaxial_window_selection checks.json.gz --verify predictions.json.gz --rust-library "$dfn_clip"
```

{download}`Frozen predictions <nonaxial_window_selection_predictions_v1.json.gz>` ·
{download}`Verified cuts and volume bounds <nonaxial_window_selection_checks_v1.json.gz>`

[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[Chamber registration scope in TopoMT #38](https://git.uibcdf.org/MolI/topomt/issues/38)

```{toctree}
:hidden:

nonaxial_window_selection_protocol
relocated_window
```
