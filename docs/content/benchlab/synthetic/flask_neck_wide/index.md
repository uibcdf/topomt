# Flask with a wide neck

Can a 1.4 Å probe reach the exterior through the nominal 5 Å neck
of the original 114-argon flask? The [paired protocol](../flask_neck_narrow/protocol.md)
checks both this case and the [narrow flask](../flask_neck_narrow/index.md)
at the same probe radius.

{download}`Original catalogue PDB <../../../../../topomt/data/synthetic/flask_neck_wide.pdb>`

## The chamber reaches the exterior

The [focused reference](../flask_neck_narrow/focused_reference_protocol.md)
certifies the entire axial segment from the origin to the positive-y
hull point. The segment passes through the 12 Å neck sample and
reaches the hull at approximately 17.046 Å. It stays strictly free
for the 1.4 Å probe.

{download}`Independent path receipt <reference_v1.json.gz>`

## Native and public result

Both strict backends find 75 local regions in one wet component.
The center, neck and hull samples share that component. The
public chamber is a `Pocket` with one child `Mouth`. All three
native anchors match the checked axial path.

[Inspect the geometry and results in Jupyter](inspect.ipynb).
{download}`Strict DFND observation <dfnd_v1.json.gz>`

```{toctree}
:hidden:

inspect
```

## Complete hull inventory

The independent exhaustive check finds one wet component with one
exterior opening. All three axial anchors belong to that component.
The incidence and anchor memberships agree with the strict native
observation.

{download}`Independent full-hull inventory <full_reference_v1.json.gz>`
