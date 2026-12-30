# Follow a delimited recess across probe radii

This experiment under [TopoMT #178](https://git.uibcdf.org/MolI/topomt/issues/178)
uses the [inferred lateral neck](lateral_neck_inference_protocol.md) and
the two reflected ends of the [paired trench](trench_and_recess_controls.md).
Use the three fixed radii 0.9375, 1.09375 and 1.25 Å. Keep the atoms,
their radii, the center hull, the DFND mesh and the strict shared-face
policy fixed within each model. Use SciPy/Qhull and the Python strict
backend with positive-area dry adjacency, no size filter and one worker.

## Freeze the interior supports and their test points

Use the selected lateral partitions at the two open radii, read from
the frozen inferred-neck receipts. Require the same plane and orientation
at both radii. For the paired control use the two already verified necks
and both distal sectors in one arrangement. The paired case tests the
identity of supplied extents. Its equal areas and volumes give no
preference to either end.

At 0.9375 Å, gather distinct exact wet-node witnesses in each distal
halfspace. Rank them by the minimum of squared distance minus squared
expanded radius over all atoms. Keep those with at least half the largest
positive margin in their own halfspace. Select the maximum first and then
up to four more by greatest minimum squared distance to the points already
selected, breaking ties by margin and then Cartesian order. Prove their
ownership in the exact clipped support. Keep their positions fixed for the
whole sweep. Include the exposed course station as a separate control.
The archived recess-centre positions are held for validation and do not
choose the new witnesses.

## Qualify identity beyond the witnesses

At the two open radii check that each distal halfspace is exhausted by
one connected piece, linked to the original parent through the selected
cut, with no direct physical opening. Check that all remaining material
connects to the original mouth after blocking the cut or cuts. Use the
archived independent volume intervals for these exact supports. Identical
halfspaces and growing expanded atom balls prove inclusion of those
supports between the two open radii.

At contact, require the full neck planes to have no strict-free planar
patch and no pass through the last contact point. Check the independent
neck geometry, the actual void volumes and their access. A connected
larger-probe void that cannot cross its neck plane and has a witnessed
inclusion in the lower-probe clipped piece lies entirely in that piece.
Keep the witnessed inclusion and inverse split of the native components
as separate evidence. A split of the native parent alone cannot assign
its children to distinct cut-defined interiors.

Use `get_probe_access_profile` on the fixed witnesses in each capture.
Record exclusions, owners, original openings and any surviving interior
witness. Cross-check a representative with the public multi-radius call.
Do not claim correspondence from local labels or loss of fit at the neck
alone. Report ambiguous or missing survivors rather than substituting a
new position after opening the high-probe captures.

For the lateral control compare the original void to the alternative
cut found at contact inside the residual pocket. Re-read that cut's
station and confirm which native parent owns it. For the symmetric pair,
require different higher-probe descendants for the two supports and retain
both. The common course still has exactly one exterior mouth. A second
descendant cannot be collapsed into the first because its volume, mouth
of origin or reference symmetry agrees.
