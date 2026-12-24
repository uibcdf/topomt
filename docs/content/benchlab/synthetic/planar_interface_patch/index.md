# A participant-facing patch with known area

Two synthetic chains occupy distinct faces parallel to the $yz$
plane. Each chain has four sites at the corners of a square of side
0.5 nm. Chain A is fixed at $x=-1/8$ nm. Chain B moves in six
frames. A decoy chain is excluded. The two participant selections
are resolved by MolSysMT on the retained input frame.

## Measure the projected facing support

Project both sets of centers along $x$ to the plane halfway
between them. Intersect the two convex polygons in that plane.
The reference area is the product of the two overlapping rectangle
widths. A zero-width interval gives a line or point, and a
negative interval gives empty support. The named patch criterion
requires a positive area and an orthogonal gap of at most 3.75 Å.

For a delivered patch, slice the actual DFND dry carriers at the
midplane and clip the slices to the patch polygon. Verify that
their interiors are disjoint and their summed area agrees with
the rectangle calculation. At the probe used here, 15 Å, a
single expanded corner sphere covers all source centers and
therefore their convex hull in each frame. The strict native
query confirms one dry bank and no wet feature.

| Frame | Gap in Å | B shift $(y,z)$ in Å | Projected overlap | Area in nm² | Atom pairs within 3.75 Å |
| --- | ---: | --- | --- | ---: | ---: |
| 0 | 2.50 | $(0,0)$ | Area | $1/4$ | 4 |
| 1 | 3.75 | $(2.50,0)$ | Area | $1/8$ | 0 |
| 2 | 2.50 | $(5,0)$ | Line | 0 | 2 |
| 3 | 2.50 | $(5,5)$ | Point | 0 | 1 |
| 4 | 5.00 | $(0,0)$ | Area beyond the patch gap | $1/4$ projected | 0 |
| 5 | 2.50 | $(6.25,0)$ | Empty | 0 projected | 2 |

The [atom-pair criterion](../contact_only_interface/index.md)
uses Euclidean center distances. The area criterion uses projected
participant supports and their orthogonal separation. Frame 1 has
a measured patch with zero qualifying atom pairs. Frame 5 has
qualifying atom pairs and no projected overlap. The patch is a
planar projection for this stated definition. Molecular surface
area uses a separate definition and geometry.

## Retain a declaration with a negative assessment

Declare the two chain endpoints in frame 4. The stored declaration
retains its source and endpoints. Its assessment records the
excessive orthogonal gap, zero qualifying atom pairs and no
delivered patch area. Keep the result separate from the projected
overlap in the table.

Trusted saved readback recovers the positive measured patch and
the negative declaration under a picometre unit policy. A different
frame, an independent capture with the same numerical result key,
and substituted participant atoms fail the corresponding bindings.
The [public reader](../../../user/reading_topography.md#register-a-projected-interface)
explicitly admits the positive patch from frame 1 and reads it by
feature ID.

## Reproduce the study

Use the {download}`six-frame planar PDB <input.pdb>` and run from
the repository root with SciPy/Qhull and one strict Python worker.

```bash
python -m devtools.benchlab.planar_interface_patch /tmp/planar_patch.json.gz
```

Download the {download}`projected patch receipt <observations_v1.json.gz>`.

The [oblique follow-up](oblique_support.md) measures the transformed
offset patch on the original dry-section carriers of the transformed capture.

```{toctree}
:hidden:

oblique_support
```
