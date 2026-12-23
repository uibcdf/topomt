# Infer transverse sections from the mouth

The [matched depressions](local_sections.md) supplied a known course
and three directions for measuring opposite walls. Can the same
shape contrast be recovered from a DFND result when the course is
hidden?

## Find a candidate on the opening

Start from the physical opening of the strict DFND `Pocket`. Its
boundary patches select the original hull face and its inward normal.
In this experiment the opening lies on a single rectangular Cartesian
face. On that rectangle, reconstruct the planar power cells of the
original atom balls. Join the free vertices along their common edges
where the whole edge clears the probe.

Take the two vertices farthest apart by shortest-path length on this
finite graph and trace their shortest path. Each accepted edge also
passes a separate all-atom segment check. The path supplies a candidate
course on the opening. Its length is a graph measurement.

Take secants around three interior positions on that path. Compare
windows of two and four probe radii. If a clear straight segment
spans all three stations and follows the intervening path within
one probe radius, use its direction. Otherwise use the wider
local secant. Turn the chosen direction through a quarter turn in
the face plane. At an inward distance of one probe diameter,
trace both rays to the atomic walls. Measure entry depth from the
opening on the same inward line. Check the roof witness and its
interior center against the original public parent and mouth.

All the geometric choices above use the atom balls and the physical
opening. The construction course enters only in the final comparison
of positions and directions.

## Controls and scope

| Control | Probe | Maximum error in direction | Local depth / width |
| --- | ---: | ---: | ---: |
| Shallow bent groove | 1.4 Å | 13.62° | 0.48–0.56 |
| Deep bent depression | 1.4 Å | 13.62° | 1.69–1.93 |
| Shallow bent groove | 1.6 Å | 13.06° | 0.49–0.59 |
| Deep bent depression | 1.6 Å | 13.06° | 1.79–2.09 |
| Straight groove | 1.4 Å | 0.00° | 1.10–1.87 |
| Compact well | 0.9375 Å | No longitudinal path | — |

Both bent models recover the same 44.26 Å path, stations and
directions at both radii. Their straight endpoint chord is blocked.
The stations lie within 0.23 Å of the construction course.
The measured widths agree between the models at each radius and
the deep model adds 11.25 Å of entry depth.

```{figure} inferred_frame.svg
:alt: Inferred path around the bend and three transverse sections on the left. Direction errors for both probes on the right stay below the 20 degree trial tolerance.

The same inferred local directions measure the shallow and deep
variants. The comparison uses the construction course only after
recovering the sections.
```

On the straight groove the length of the endpoint chord divided
by the equivalent opening diameter is 1.463. A screen of 1.5 would
discard it. The local secants miss the known direction by 27.77°
at the first and last stations. A clear sub-chord spans the middle
63.82% of the inferred path and gives the known direction at all
three stations. The straight groove's depth-to-width range overlaps
the deep bent model's range. Use depth relative to local width as
a shape measurement alongside the distribution and coverage of exits.

The compact well retains its physical mouth. The planar graph yields
no longitudinal path for it. Both strict backends agree on the six
captures, including their wet and dry signatures and the original
`Pocket` and `Mouth` in each result.

The method describes local frames on the exposed aperture and the
sections reached from it. A depression with a covered extension has
additional support beneath the roof. Describing its full route requires
evidence across that interior. All trials use a single rectangular
opening plane. The measurements leave public classification unchanged.

The [protocol](inferred_frame_protocol.md) fixes the measured controls,
the two secant scales and the comparison with the supplied course.

```bash
python -m devtools.benchlab.inferred_mouth_frame inferred_frame.json.gz
python -m devtools.benchlab.plot_inferred_mouth_frame inferred_frame.json.gz inferred_frame.svg
```

Add `--rust-library /path/to/lib_dfn_clip.so` to compare both strict
clipping backends. {download}`Download the observations <inferred_frame_v1.json.gz>`.

```{toctree}
:hidden:

inferred_frame_protocol
```
