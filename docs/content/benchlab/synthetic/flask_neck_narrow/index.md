# Flask with a narrow neck

Does a 1.4 Å probe still connect the original 94-argon chamber
to the exterior through the nominal 2.5 Å neck? The [paired protocol](protocol.md)
checks the entire hull, including possible detours around a
blocked axial segment. The companion keeps the same nominal
chamber with a [wider neck](../flask_neck_wide/index.md).

{download}`Original catalogue PDB <../../../../../topomt/data/synthetic/flask_neck_narrow.pdb>`

## The chamber is enclosed

The [focused reference](focused_reference_protocol.md) checks a
convex surface defined by the chamber atoms and the first neck
ring. The origin fits the probe and is strictly inside that surface.
Expanded atoms cover all 160 triangular faces. Any path from
the center to the exterior would have to cross a covered face.
The sampled axis intersects the excluded region before reaching
the neck anchor.

{download}`Independent enclosure receipt <reference_v1.json.gz>`

## Native and public result

The strict Python and Rust graphs agree, with 103 local regions
in six wet components. The chamber center belongs to a public
`Void` with no mouths. Five separate `Pocket` features each have
one `Mouth` at the exterior. The native anchors and the independent
enclosure result agree on the state of the central chamber.

[Inspect the geometry and results in Jupyter](inspect.ipynb).
{download}`Strict DFND observation <dfnd_v1.json.gz>`

```{toctree}
:hidden:

protocol
focused_reference_protocol
inspect
```

## Complete hull inventory

The independent exhaustive check finds six wet components and five
exterior openings. The center belongs to the component with zero
openings. The component-to-opening inventory and the memberships
of the three axial anchors agree with the strict native observation.

{download}`Independent full-hull inventory <full_reference_v1.json.gz>`
