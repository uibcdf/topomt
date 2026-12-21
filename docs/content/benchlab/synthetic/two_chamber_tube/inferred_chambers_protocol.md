# Predict the chamber boundary before measuring it

Use the frozen `throat_first` and `narrow_interval` controls at their
starting, last connected and first separated probes. Use both the
16-site mesh and the 20-site mesh with buried atoms. The four added
atoms leave the accessible space unchanged.

For each connected result, query the axial throat by the registered
parent ID. Use its minimum and its own opening chord to orient a
plane through the minimum. The fixture has a straight chord along
the first coordinate. At the first separated sample, reuse the plane
from the last connected sample as a fixed selection. It has no new
two-opening parent at that radius.

Only after defining the cuts, compare their locations and the two
clipped domains with the frozen supplied-plane reference. Measure
both sides of every wet region in three dimensions. An opening
belongs to a side when all its carrier triangles lie on that side
and every incident wet region contributes positive volume there.
Use the independent clipped-domain certificates to check connected
pieces and distinct physical openings. A patch on the new plane is
an internal opening of the original tube.

Require simultaneous overlap of the outward volume bounds with the
independent reference at the same radius across both meshes. A
region may contribute to both clipped sides. Check its two
contributions sum to the original volume. Measure both pieces of the
crossing node before closure, and check that the separated
descendants stay on their respective sides after closure. Record
the incidence, geometry and uncertainty. This test evaluates the
plane predicted from an axial minimum on a straight synthetic tube.
