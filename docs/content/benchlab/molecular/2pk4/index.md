# Mouths across hull faces in 2PK4

A single physical opening can extend across several hull planes.
How often does a one-plane course apply on a molecular input? We
used the archived 2PK4 input with 745 retained sites, including the
heteroatom records, one frame and a 1.4 Å probe. Strict DFND used
SciPy/Qhull. For each opening we grouped its original patches by
exact coplanarity of the supporting atom triangles.

The 13 registered pockets each have one physical opening. Only
three of those openings are planar. Six span two planes. The
remaining four span 3, 4, 5 and 66 planes respectively. Plane counts
describe the support of each opening. The opening identity stays
the same across the grouped patches. These results limit where a
single-plane course can be applied without an explicit choice of
local support.

The receipt contains the original patch IDs, planes and polygons.
The polygons describe supporting faces of the hull. The captured
free patches determine the area available to the probe center.
Whole-pocket shape assignment would additionally require evidence
about the interior of each pocket.

{download}`Archived 2PK4 input <../../../../../topomt/data/CASTp_3.0_server/2pk4.zip>` ·
{download}`Archived input identity and exact mouth charts <mouth_pilot.json.gz>`

```bash
out=$(mktemp -d)
python -m devtools.benchlab.molecular_mouth_pilot 2pk4 "$out/2pk4.json"
```
