# How deep can the probe enter from above?

The [shallow bowl](surface_bowl_shallow_d2/index.md),
[deep bowl](surface_bowl_deep_d6/index.md) and
[surface groove](surface_groove/index.md) each have one `Pocket`
and one `Mouth` in strict DFND at both tested probe sizes.
The shapes leave different amounts of room for the probe center.

Draw a vertical line from above and find where it enters the
atomic-center hull. For a probe that fits there, go down until
the first atomic contact or the lower hull. The length of that
free segment is the entry depth on this line. Halfway down the
central line, find the first contact or hull boundary in each
of the four lateral directions. The sum of opposing distances
gives the span along each axis at the same position.

## Depth and sideways room tell different stories

| System | Probe radius | Central entry depth | x span | y span | Open vertical lines |
| --- | ---: | ---: | ---: | ---: | ---: |
| Shallow bowl | 1.4 Å | 0.855 Å | 5.491 Å | 5.013 Å | 1 of 13 |
| Shallow bowl | 2.2 Å | Blocked | — | — | 0 of 13 |
| Deep bowl | 1.4 Å | 4.004 Å | 8.314 Å | 8.486 Å | 13 of 13 |
| Deep bowl | 2.2 Å | 3.189 Å | 5.035 Å | 5.102 Å | 6 of 13 |
| Surface groove | 1.4 Å | 3.041 Å | 21.498 Å | 3.498 Å | 11 of 13 |
| Surface groove | 2.2 Å | 2.173 Å | 19.393 Å | 2.076 Å | 5 of 13 |

Both bowls give comparable spans along x and y where the central
line admits the probe. At 1.4 Å the probe enters about 4.7 times
deeper in the deep bowl. The groove sits between the two bowls
in depth. Its longitudinal span is over six times its transverse
span. These measurements describe the sampled positions in the
supplied Cartesian frame. The open-line counts describe the fixed
sampling pattern. Read them alongside the [area and wall measurements](surface_groove/opening_shape.md)
when considering the extent of the opening.

## The shallow bowl has an opening between the sampling lines

At 2.2 Å every preselected roof position in the shallow bowl is
excluded. DFND still gives `POC-1` and its `MOU-1`. Use an exact
representative of that mouth at approximately
(-0.184, 0.581, 3.675) Å to check what the sample missed.
The atom-ball geometry gives a free vertical depth of **0.09457 Å**
before contact with source atom 46 in zero-based PDB order.
The point halfway down that segment is inside the same pocket
and reaches the same physical opening in both strict backends.
This position provides positive evidence for the mouth. The
blocked lines alone leave room for openings between them.

## Replay

The [protocol](open_depression_depth_protocol.md) fixes the original
atomic models, locations and proof tolerances. The received atom
coordinates and radii are shared by the strict DFND queries and the
independent all-atom rays. Each archive stores exact station coordinates,
outward distance bounds, stopping events and source atom IDs together
with the public parents and mouths.

```bash
python -m devtools.benchlab.open_depression_depth surface_bowl_shallow_d2 shallow.json.gz
python -m devtools.benchlab.open_depression_depth surface_bowl_deep_d6 deep.json.gz
python -m devtools.benchlab.open_depression_depth surface_groove groove.json.gz
```

Add `--rust-library /path/to/lib_dfn_clip.so` to compare both clipping
backends with the same SciPy/Qhull triangulation in each case.
Download the receipts in the shallow and deep bowl case pages
and the {download}`groove receipt <surface_groove/surface_groove_roof_depth_v1.json.gz>`.

```{toctree}
:hidden:

open_depression_depth_protocol
```
