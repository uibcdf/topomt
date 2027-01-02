# Mouths across hull faces in 2PK4

For the comparison using **the same 630 protein atoms, radii and probe**
in DFND and OpenCASTp, start with the [matched region study](matched_regions.md).
It follows a probe between two local pockets and checks every open and
sealed region independently. The first experiment below includes the
ligand and waters.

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

## Compare geometry on the captured frame

On the 745 selected sites, all 19 OpenCASTp features share at
least one tetrahedral carrier with strict DFND. The original
CASTp archive has seven pocket rows in its own result model.
Its original atom map binds back to the archive PDB. Five rows
share at least one atom with a DFND tetrahedral support list.
The other two have no such intersection. Tetrahedral support
and provider-reported lining are different atom roles, so
this comparison gives a spatial lead and preserves both lists.

The 66-plane opening of `POC-1` has 80 free patches with a
combined free area of about **1,129.89 Å²**, computed on the
atomic-center hull. The planar opening of `POC-12` has one
patch with about 0.00751 Å² of free area. The sum of the
individual patch bounds agrees with the respective opening
bound in each case. Each still has one `Mouth` in the registry.

## Probe fit at the deposited ligand

Select the 630 protein atoms on the deposited frame for the
probe calculation. Use the nine original ACA heavy-atom centers
as fixed positions in the same frame. For every position verify
the minimum distance to the surface of the selected protein
spheres with an exact all-atom check.

| Probe (Å) | Points that fit and reach the exterior | Points blocked |
| --- | ---: | ---: |
| 1.0 | 8 of 9 | N6 |
| 1.4 | 5 of 9 | O1, O2, C5 and N6 |

The five positions available at both radii belong to one open
region in each query. Follow them by their original source atom
indices. Their owner is named `POC-1` at 1.0 Å and `POC-2`
at 1.4 Å. Independently testing each position gives a first
control for a larger ligand-occupancy study on molecular supports.
Collective ligand fit and dynamics require distinct measurements.

{download}`Matched comparison and deposited ligand measures <static_panel_v1.json>` ·
[Three-structure comparison](../static_comparison.md)

## Expanded molecular comparison

Pocketeer reports zero pockets when all 745 heavy atoms of the
archived frame are retained. On the same frame with the 630 protein
atoms, it reports three pockets. Each has a sampled alpha-sphere
center assigned to a DFND pocket. AlphaSpace2 reports 72 groups
on the full input and 61 on the protein-only input. The two receipts
identify their separate prepared atom arrays.

[Twenty-system comparison](../provider_comparison_20.md) ·
{download}`Matched provider receipt <provider_panel_v2.json.gz>` ·
{download}`Protein-only control <provider_protein_control_v2.json.gz>`

## Exact check of the discrepant channel calls

The [exit comparison](exit_comparison.md) checks all seven mouths
reported by OpenCASTp in its three channel calls. Each tested mouth
can reach the same hull exit along a continuous path inside the
DFND pocket.

```{toctree}
:hidden:

exit_comparison
matched_regions
```
