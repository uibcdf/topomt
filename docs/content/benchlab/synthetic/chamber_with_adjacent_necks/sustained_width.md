# Sustained width distinguishes the two east boundary controls

The [adjacent-neck challenge](index.md) shows why a narrow section
farther along the arm can make the actual chamber window look large
by comparison. Here the reference for arm width is a longitudinal
segment. The [registered measurement](sustained_width_protocol.md)
uses the last 2.5 Å of the square sleeve inside the hull. The
independent verifier measures its free volume at the 0.9375 Å probe.
The volume divided by the segment length gives its mean free area.

| East-arm control | First section (Å from center) | First area bounds (Å²) | Terminal mean area (Å²) | First section relative to the arm |
| --- | ---: | ---: | ---: | --- |
| Moved neck | 2.5 | 1.484–1.524 | 0.915922 | Wider |
| Separated necks | 2.5 | 0.405–0.421 | 0.606273 | At most as wide |
| Adjacent necks | 2.5 | 0.405–0.421 | 0.915922 | At most as wide |
| Shifted neck plane | 2.734375 | 0.405–0.421 | 0.915922 | At most as wide |

In the moved-neck case, the wider first section lies inside the
chamber. The actual window at the second section is within the arm's
width. In the adjacent-neck case, the first window is also within the
arm's width, even though the second neck is much tighter. The exact
area and volume bounds in the archive keep all of these comparisons
resolved. The displayed terminal means are rounded.

This measurement uses the registered stations, an axial sleeve and a
fixture-supplied length. A chamber detector still needs to choose a
representative arm segment and bound areas over inferred position
intervals. Test a short arm or a tapered arm before relying on the
terminal sleeve as a general reference. [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

The [interval-area comparison](../chamber_with_short_arm/comparison.md)
now tests this reference with a short arm, a tapered arm and the
original controls.

{download}`Checked volume and section-area bounds <sustained_width_v1.json.gz>`

```sh
python -m devtools.benchlab.chamber_arm_width reference.json.gz sustained_width.json.gz
```
