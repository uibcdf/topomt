# Can a 1.4 Å probe move between two reported pockets?

**Yes, in 2PK4 it can move between OpenCASTp pockets 1 and 3** with
the CASTp-compatible radii. A straight path hits Tyr2. A path with one
turn clears all 630 protein atoms and stays inside their convex hull.
DFND places both pockets in the same connected region. OpenCASTp
labels the turn as exterior and reports the two local pockets separately.

This example lets us test three questions separately. Where does the
probe fit? Which positions can it reach without leaving the hull?
Which parts of that space does a detector select as pockets?

## The same atoms on both sides

The main comparison uses the 630 heavy atoms of the protein in the
deposited frame. Both calculations omit ACA and all 106 waters. **Read
across one row to compare methods.** Moving down a row changes the
physical model. The coordinates, original atom IDs, order and probe
radius stay fixed across these three rows.

| Atomic radii | DFND open / sealed | Independent open / sealed | OpenCASTp literature pockets / voids | OpenCASTp compatible pockets / voids |
| --- | ---: | ---: | ---: | ---: |
| Elemental van der Waals | 14 / 6 | 14 / 6 | 3 / 6 | 3 / 6 |
| ProtOr | 10 / 4 | 10 / 4 | 3 / 4 | 3 / 4 |
| CASTp-compatible ProtOr | 10 / 4 | 10 / 4 | 3 / 4 | 3 / 4 |

Each open DFND region has one connected opening on the hull. Each
sealed region has an individually matched OpenCASTp void. Neither
method reports a channel on the protein alone. Agreement on the
location of a void leaves its exact physical boundary a separate
question.

DFND and both OpenCASTp calculations receive the same ordered arrays
within each row. We also checked the returned OpenCASTp mesh. It uses
every input site, preserves the atom map and has exactly the expected
coordinates and expanded radii after conversion from nm to Å. OpenCASTp
uses a five-decimal grid for its filtration. The independent checker uses
the exact binary64 values received in nm. All results here refer to
fixed spheres with strictly positive clearance.

For the last row the compatible OpenCASTp export reproduced **all seven
regional records in both archived servers**, CASTp3 and CASTpFold. We
matched PDB atom serial sets per region, mouth membership and all
printed fields in the regional and mouth tables after aligning region
IDs. This checks the reconstruction against the saved output. The
archives do not expose the servers' internal radius arrays.

## Why three pockets can occupy two connected regions

DFND follows connected free space inside the convex hull of the atom
centers. OpenCASTp selects groups of weighted tetrahedra using flow to
terminal cells or the exterior. We replayed that selection and checked
the groups against each public OpenCASTp result. Its exterior label
can apply to a point **inside** the hull.

| OpenCASTp local pocket | DFND parent with elemental radii | DFND parent with either ProtOr profile |
| --- | --- | --- |
| 1 | `POC-3` | `POC-3` |
| 2 | `POC-4` | `POC-4` |
| 3 | `POC-1` | `POC-3` |

Identifiers apply within each calculation. For each profile both
OpenCASTp modes give the correspondence shown. With CASTp-compatible
radii the two modes select 15 versus 18 tetrahedra for pocket 1 and
9 versus 10 for pocket 2. Both select two tetrahedra for pocket 3.
The change of mode alters local extent while preserving the counts here.

For the CASTp-compatible comparison, **eight** of the ten open
regions have no selected local pocket. For elemental radii, **eleven**
of fourteen have none. We located the free pieces on OpenCASTp's own
mesh against the independent reference. In these unmatched regions,
all such pieces lie in cells assigned to the exterior. That explains
the count difference without implying that those positions are blocked.
It also cautions against interpreting every open component as a distinct
binding site.

## A path that can be checked directly

The same three points work for both ProtOr profiles and both choices of
OpenCASTp policy. The coordinates are in the original frame.

| Point | x (Å) | y (Å) | z (Å) | OpenCASTp | DFND |
| --- | ---: | ---: | ---: | --- | --- |
| Start | 12.689120 | 6.082272 | 4.890891 | Pocket 1 | `POC-3` |
| Turn | 13.159719 | 5.589923 | 2.354286 | Exterior | `POC-3` |
| End | 14.965935 | 4.676974 | 1.659826 | Pocket 3 | `POC-3` |

For each segment we minimized the distance from each atom center to
the entire closed segment and subtracted the corresponding atomic
radius. The smallest clearance along the direct chord is between
**1.175035 and 1.175036 Å**, limited by Tyr2 OH. On the two-segment
path it is between **1.618302 and 1.618303 Å**, limited by Gly60 CA.
All three points are strictly inside the hull, which is convex. This
proves a connection at 1.4 Å without an excursion outside the hull.
The path can cross exposed space. It establishes neither a buried
tunnel nor the widest possible route.

## Which parts of a mouth can a probe cross?

For a second comparison we fixed the boundary as well as the atoms.
For each OpenCASTp feature we took the union of its tetrahedra. We
intersected the independently checked power cells with that union,
keeping every atom as an obstacle. We also applied the strict DFND
local calculation to those same tetrahedra. The two calculations
agree on the grouping of traversable faces. These supplied boundaries
are a diagnostic. They do not add automatically detected subpockets
to `Topography`.

With CASTp-compatible radii and policy the three reported mouths
contain 4, 3 and 2 triangle records. Respectively **2, 1 and 2**
of those triangles have any space for the center. Each mouth still
admits passage. OpenCASTp chooses triangles by alpha-complex membership
and neighboring pocket membership. A triangle in that list alone
cannot certify passage through its interior.

We checked each of the four fully blocked triangles a second way.
Subdivide the triangle at its edge midpoints. For every final
subtriangle, one atom expanded by a **smaller 1.39 Å probe** covers
all three corners. Convexity guarantees coverage of its entire
interior. The four triangles therefore remain blocked at 1.4 Å.
This observation concerns the triangle list. It does not measure
the error in any analytical mouth area.

## What happens at the ligand?

We used the nine deposited ACA heavy-atom positions as queries while
keeping ACA out of both receptor calculations. The independent checker
and DFND agree on fit, region and exterior access.

| Radii | ACA positions that admit the probe | Blocked positions |
| --- | --- | --- |
| Elemental | C1, C2, C3, C4, C6 | O1, O2, C5, N6 |
| Either ProtOr profile | C1, C3, C4, C5, C6 | O1, O2, C2, N6 |

The five free positions lie in `POC-2` in each query. Both OpenCASTp
policies assign their tetrahedra to the exterior. With CASTp-compatible
radii we found 62 free pieces across 60 exterior tetrahedra in this
region. Retaining that region makes the five positions available for
inspection. An individual spherical probe at an atom center tests a
different question from fitting the intact ligand or predicting affinity.

## Independent checks and limits

The checker reconstructs a global partition from the atomic spheres.
Within each power cell a single expanded atom determines exclusion.
Free vertices and fully free edges recover connectivity, including
separate connected patches on the hull. The checker verifies the
proposed cells against all input inequalities using rational arithmetic.
It does not take DFND links or OpenCASTp flow labels as reference edges.

We joined every DFND node and face witness to a reference vertex by
an independently checked free segment. A hull witness must remain
on its supporting plane. We required a one-to-one correspondence
between global components and agreement on the openings of each.
In reverse, we queried DFND at all unique reference vertices and
at the midpoints of all verified free edges.

| Radii | DFND nodes / face patches | Free vertices / edge midpoints | Excluded vertices | Disagreements |
| --- | ---: | ---: | ---: | ---: |
| Elemental | 464 / 666 | 701 / 979 | 3,829 | 0 |
| ProtOr | 427 / 616 | 666 / 939 | 3,711 | 0 |
| CASTp-compatible ProtOr | 427 / 616 | 666 / 939 | 3,711 | 0 |

These results support DFND's connectivity and opening assignments for
this model. A connected parent can still contain distinct local pockets.
The comparison leaves their automatic subdivision and biological
significance open. It provides no general accuracy ranking.

## Preparation controls

We kept the elemental radii and repeated the paired analysis on two
other selections. The ligand contributes nine atoms and the waters
contribute 106 oxygen atoms.

| Input to both methods | DFND and reference open / sealed | OpenCASTp literature pockets / channels / voids |
| --- | ---: | ---: |
| Protein and ACA, 639 atoms | 15 / 6 | 3 / 0 / 6 |
| Deposited frame, 745 atoms | 13 / 3 | 13 / 3 / 3 |

The three [channel calls](exit_comparison.md) occur only with the
waters present in these controls. The single tetrahedron of channel 2
has four water oxygens as vertices. Each selection has its own hull.

## Evidence and replay

The receipts contain per-atom radii in nm in PDB coordinate-row order,
input and certificate hashes, component assignments, local tetrahedra
and mouth faces. The selections are prefixes of this particular PDB.
The protein receipts include both numerical policies, the flow trace
and the ligand checks. The ProtOr receipts include the connecting path.

{download}`Protein, elemental <topology_protein_v1.json>` ·
{download}`Protein, ProtOr <topology_protein_protor_v1.json>` ·
{download}`Protein, CASTp-compatible ProtOr <topology_protein_castp3_v1.json>` ·
{download}`Protein with ACA <topology_no_water_v1.json>` ·
{download}`Deposited frame <topology_deposited_v1.json>`

Use the [pinned OpenCASTp source and stock Rust clipper](../provider_comparison.md#evidence-and-replay).
Run one case at a time with SciPy/Qhull and one worker. Each command
compares the complete generated record with its saved counterpart.

    python -m devtools.benchlab.molecular_topology_audit protein_castp3
    python -m devtools.benchlab.molecular_topology_audit protein_protor
    python -m devtools.benchlab.molecular_topology_audit protein
    python -m devtools.benchlab.molecular_topology_audit no_water
    python -m devtools.benchlab.molecular_topology_audit deposited
