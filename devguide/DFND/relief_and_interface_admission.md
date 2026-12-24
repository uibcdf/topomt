# Admission of a dry relief record and a projected interface

This delivery implements a bounded slice of
[#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
[#38](https://git.uibcdf.org/MolI/topomt/issues/38). It follows
the [static route](../topography_implementation_route.md) and the
existing [spatial reference contract](../topography_spatial_support.md).

## Dry relief evidence

The [dry admission replay](../../devtools/benchlab/dry_relief_admission.py)
receives the exact grouped volume and the competing tip
hypotheses from the [checked folded control](../../docs/content/benchlab/synthetic/dry_cap_and_buried_core/competing_relief.md).
It preserves group source atoms, each candidate's volume, their
overlap and the unassigned volume. The group has volume $5/6$ nm³,
and the individual outcome is unresolved. Saving and reading under
a different unit policy preserves the record. A foreign capture with
the same numerical result key cannot reuse it. This is a typed
developer record for qualifying admission. A public dry feature
still needs a support definition for the admitted group and a
separate registration gate.

## Molecular participants and explicit admission

Call `declare_interface` with two nonempty disjoint MolSysMT
selections. Resolve both on the retained selected frame, map them
to original source rows, and deduplicate declarations by resolved
members and occurrence. The declaration contains immutable
endpoints and a frame. Swapping the selection order keeps the ID.
Its origin is `declared` and it is independent of the DFND bank flag.

`evaluate_projected_interface` qualifies the projected overlap of
two rectangles on distinct planes of a supplied Cartesian axis.
Each participant supplies four corners. Together they cover all
eight captured atoms. The result must have one dry bank under
strict shared faces and positive-area dry adjacency. The area
comes from exact rectangular intersection. Disjoint clipped dry
sections verify the physical support on the captured mesh. The
inclusive gap is an explicit length quantity.

| Assessment | Projected geometry | Admitted area and support |
| --- | --- | --- |
| `measured` | Positive overlap within the gap limit | Exact positive area in nm² and immutable two-dimensional support |
| `zero_area` | Edge or point within the gap limit | Zero area and no registered support |
| `empty` | Empty overlap within the gap limit | Absent patch area |
| `gap_excluded` | Separation exceeds the limit, with projection retained | Absent patch area |
| `unsupported_geometry` | Input is outside the qualified planar dry scope | Absent patch area |

`register_projected_interface` evaluates that bounded request and
admits only its positive-area support. It creates a mixed
`Interface` and exposes the saved assessment by the current
feature ID. The associated atoms describe participant footprints.
The result is a geometric projection on a supplied axis with
no solvent-accessible area or cavity-volume assignment.
The support key uses the association, axis and exact polygon.
The source occurrence, mesh, probe and result remain in
`SpatialContext`. The operation leaves native interface flags and
other feature families unchanged.

## Registry lifecycle

Reusing a captured patch returns its existing feature ID. Its
immutable admission record retains the original maximum gap.
A failed measurement or registration leaves the declaration and
feature registry intact. Rename moves the patch evidence with its
feature. Removal or replacement clears the admission evidence
while preserving the declaration. Removing a declaration requires
removing its registered patches first. Ordinary feature addition
cannot attach this support by copying an ID or a feature object.

Both copy modes own independent dictionaries for declarations and
patches. The records they share are immutable. Trusted pickle
readback preserves exact nm coordinates, rational areas and
source identities. Existing pickles have empty interface registries
on restore. A different source occurrence creates its own
association ID even if the calculations agree.

The [reader example](../../docs/content/user/reading_topography.md#register-a-projected-interface)
executes the full explicit route on the captured planar fixture.
Tests cover a positive patch, line and gap controls, unit
readback, two other projection axes, independent capture, replacement
and removal. The projected analysis records the completed TopoMT
component analysis through optional Ackredit, including saved
readback of those references. A getter reads the stored result.
