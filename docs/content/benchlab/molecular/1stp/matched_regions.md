# Does the biotin site in 1STP have a second way out?

**A 1.4 Å probe can cross a second local opening with elemental
radii. The same opening is blocked with either ProtOr profile.**
In all three calculations the surrounding region has a single
connected opening on the convex hull of the protein atom centers.
This distinction matters when interpreting a channel at a binding site.

## Freeze the receptor first

We used chain A from the archived 1STP frame. Both calculations
received the same 901 protein heavy atoms in PDB row order. We removed
all 84 crystallographic waters and the 16 biotin heavy atoms from both.
We kept the biotin coordinates for a separate check. This is a static
single-chain study. It does not establish accessibility in an assembly
or model relaxation after removing the ligand.

Within each row we checked the atom indices, coordinates and radii
received by both detectors, including the expanded radii on the
OpenCASTp mesh. The probe is always 1.4 Å. Moving between rows
changes only the atomic radius profile on the common input.

| Atomic radii | DFND open / sealed | Independent open / sealed | OpenCASTp pockets / channels / voids | Site containing 12 free biotin positions |
| --- | ---: | ---: | ---: | --- |
| Elemental van der Waals | 7 / 3 | 7 / 3 | 7 / 2 / 3 | Channel 1 |
| ProtOr | 7 / 3 | 7 / 3 | 5 / 1 / 3 | Pocket 1 |
| CASTp-compatible ProtOr | 7 / 3 | 7 / 3 | 5 / 1 / 3 | Pocket 1 |

Both OpenCASTp policies give the counts shown. They select different
sets of tetrahedra for some features. The compatible export on the
last row reproduces **all nine records in each archived server
result**, CASTp3 and CASTpFold. We compared atom and mouth membership
and all printed regional and mouth table fields. The server archives
expose the output, while the exact input arrays are available for the
two local methods.

## Follow the same triangle across the three models

The second mouth of the elemental channel at the biotin site is one
triangle. Its vertices are Leu25 CD1, Trp108 CZ2 and Asp128 OD1
(zero-based PDB coordinate rows 98, 710 and 858). This triangle is
also on the boundary of the ProtOr pocket. We can therefore ask
exactly the same question on exactly the same surface.

| Radii | Largest probe radius on this triangle (Å) | Can a 1.4 Å probe cross? |
| --- | ---: | --- |
| Elemental | 1.417263–1.417264 | Yes |
| ProtOr | 1.327540–1.327541 | No |
| CASTp-compatible ProtOr | 1.330705–1.330706 | No |

For example, Asp128 OD1 has a radius of 1.52 Å in the elemental
model, 1.42 Å in ProtOr and 1.40 Å in CASTp-compatible ProtOr. Leu25
CD1 and Trp108 CZ2 also change between the elemental and ProtOr models.
The calculation includes every other protein atom as a possible obstacle.

The local change from channel to pocket is consistent with the
change in passage when using either ProtOr profile. DFND reproduces the
two local openings on the elemental channel boundary and one on
the ProtOr pocket boundary when supplied with the corresponding
OpenCASTp tetrahedra. This is a diagnostic with a known boundary.
The public DFND analysis assigns the site to the larger `POC-1`
in all three runs.

## Follow the channel in the server-compatible result

The remaining channel with ProtOr radii is at a **different site**.
It consists of one tetrahedron with vertices His127 CB, His127 ND1,
Asp128 C and Thr129 OG1. Both ProtOr profiles give the following
bounds on the three reported triangles.

| Local mouth | Triangle by PDB coordinate row | Limiting radius (Å) | Passage at 1.4 Å |
| --- | --- | ---: | --- |
| A | 846, 848, 865 | 1.447697–1.447698 | Yes |
| A | 846, 854, 865 | 1.397511–1.397512 | No |
| B | 848, 854, 865 | 1.415417–1.415418 | Yes |

Both mouths admit the probe. One triangle in A is blocked by a margin
of only about 0.0025 Å. It admits a 1.39 Å probe, so proving coverage
at that smaller radius would fail. The narrow numerical brackets
describe a calculation on fixed spheres. Experimental positions and
the choice of atomic radii do not have this precision.

Every reported channel triangle has protein atom centers on both
sides of its plane. Its relative interior lies inside the hull. In
both OpenCASTp modes, every channel in this study has two connected
local openings belonging to the same global region, `POC-1`. That
region has just one connected opening on the hull. A local passage
can therefore be real even when the whole region has only one
connection to the exterior.

## Check the deposited biotin positions

We tested each of the 16 biotin atom centers separately as a possible
probe position. With both ProtOr profiles, 12 admit the probe. O11,
O12, N1 and O3 are excluded. The 12 free points lie in OpenCASTp
pocket 1 and in DFND `POC-1`. With elemental radii the same 12
positions fall in OpenCASTp channel 1, and O12 also becomes free.
OpenCASTp assigns the O12 position to its exterior. DFND keeps all
13 free positions in `POC-1`.

The closest atom limiting O12 is the backbone nitrogen of Asn49
(row 250). Its assigned radius changes from 1.55 Å to 1.64 Å.
The limiting probe radius at O12 drops from 1.401855–1.401856 Å
to 1.311855–1.311856 Å. This is a second, independent example of a
radius-sensitive decision.

In [2PK4](../2pk4/matched_regions.md) all five free ligand positions
fell in the OpenCASTp exterior. Here the main local feature contains
12 free biotin positions. The two examples show why a global region
and a local pocket are useful at different stages of site analysis.
Fitting a single sphere at these positions cannot establish passage
of intact biotin, binding affinity or a ranking of pocket detectors.

## What the independent checks establish

We repeated the [global region and hull checks](../2pk4/matched_regions.md#independent-checks-and-limits)
on all 901 spheres. We verified every DFND node and face witness and
queried DFND in reverse at every unique free or excluded reference
vertex and every free-edge midpoint. The 25,091 queries across the
three models include repeated positions. The three sealed regions in
each calculation matched the three OpenCASTp voids individually.

| Radii | DFND nodes / face patches | Free vertices / edge midpoints / excluded vertices | Disagreements |
| --- | ---: | ---: | ---: |
| Elemental | 865 / 1,315 | 1,393 / 2,114 / 4,993 | 0 |
| ProtOr | 831 / 1,273 | 1,317 / 1,997 / 4,981 | 0 |
| CASTp-compatible ProtOr | 831 / 1,273 | 1,318 / 1,999 / 4,979 | 0 |

On each OpenCASTp region we clipped the independent power cells to the
union of the selected tetrahedra. Strict DFND on those same supports
agreed on which faces form each opening. We also tested each mouth
triangle directly. At a fixed probe radius the difference of two
atomic powers is affine. Clipping by these inequalities divides the
triangle into polygons with one limiting sphere each. The maximum
power on each polygon occurs at a vertex. Coverage by a subset of
spheres proves exclusion. We accept a free point only after testing
it against every atom. Bisection with new planes at each radius gives
the reported bounds. Exact tangency is excluded.

The public DFND output preserves global connectivity. It groups the
five local pockets and the small channel of the compatible model in
one parent. The six other open regions contain only free pieces that
OpenCASTp assigns to the exterior. Automatic recovery of comparable
local features within a DFND parent remains a separate task.

## Evidence and replay

{download}`Archived frame and CASTpFold output <../../../../../topomt/data/CASTpFold_server/1stp.zip>` ·
{download}`CASTp3 archive <../../../../../topomt/data/CASTp_3.0_server/1stp.zip>`

{download}`Elemental <topology_protein_v1.json>` ·
{download}`ProtOr <topology_protein_protor_v1.json>` ·
{download}`CASTp-compatible ProtOr <topology_protein_castp3_v1.json>`

Use the [stock Rust clipper and pinned OpenCASTp source](../provider_comparison.md#evidence-and-replay).
Each command uses one worker and checks the complete saved result.

    python -m devtools.benchlab.molecular_topology_audit --case 1stp protein_castp3
    python -m devtools.benchlab.molecular_topology_audit --case 1stp protein
    python -m devtools.benchlab.molecular_topology_audit --case 1stp protein_protor
