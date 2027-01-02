# Do the reported channels in 2PK4 have separate exits?

On identical input, OpenCASTp reports two channels and a branched channel
where DFND reports one connected pocket, `POC-1`, with one opening on the
atomic-center convex hull. We checked whether these calls disagree about
where a spherical probe can actually go.

The calculation uses all 745 heavy atoms in the archived frame, retains the
deposited heteroatoms, and assigns the same MolSysMT elemental van der Waals
radii to both detectors. The probe radius is 1.4 Å. OpenCASTp uses its
`literature` definition and DFND uses strict shared-face connectivity and
SciPy/Qhull. The ordered coordinates, radii and atom indices reproduce the
original 2PK4 panel fingerprint.

## Seven internal mouths lead to one exit

All **28 reported mouth triangles** in the three discrepant OpenCASTp
features have relative interiors inside the atomic-center hull. For each
triangle, the exact plane test finds atomic centers on both sides. Some
edges of an internal triangle can still lie on the hull.

The validator confirmed 24 free positions on these triangles. All 24
positions are strictly inside the hull after moving one edge witness
toward its triangle's centroid. DFND assigns them all to `POC-1`.
For each of the seven reported mouths, we also found a continuous
route from one fixed witness to the **same hull point**, then certified
an outward continuation to infinity. The routes join at a common
point strictly inside the hull before reaching that exit.

| OpenCASTp feature | Mouth triangles | Capacity lower bounds along the verified routes (Å) |
| --- | ---: | --- |
| `branched_channel:1` | 14 + 2 + 3 | 1.413760, 1.411321, 1.413041 |
| `channel:1` | 4 + 1 | 1.408617, 1.408617 |
| `channel:2` | 2 + 2 | 1.408742, 1.402369 |

The straight chord from the earlier common carrier witness to the
verified exit collides with expanded atoms. The independent search
found a five-segment detour with a capacity of **1.413760–1.413761 Å**.
It crosses triangle **75–665–742** of the first branched-channel
mouth before it reaches the hull. A search for a route avoiding all
triangles of that branched channel left the bypass question unresolved.
These capacities describe the measured paths. The optimum among all
paths remains open.

## How to interpret the two results

In the tested OpenCASTp definition a triangle outside the alpha complex
can contribute to a mouth when its neighboring tetrahedron is outside the
active pocket set. The [subsequent check](matched_regions.md) found
passage through 24 of the 28 triangles, with at least one traversable
triangle per mouth. The DFND opening for `POC-1` refers to a connected
patch of the atomic-center hull. The checked 2PK4 witnesses establish
internal transitions in one connected free space with a verified route
out. Both descriptions can be useful. One describes cuts between
retained regions and the other describes physical communication with
the exterior of the hull.

The original lattice search left the routes to the other 12 DFND
openings unresolved. The later [independent region check](matched_regions.md)
on the same 745 atoms found 13 open regions, each with a single
connected hull opening, and three sealed regions. Reaching another
opening from `POC-1` requires leaving the hull. The comparison of
whole-region volumes remains open.

## The hull patches form a connected opening

The validator checked the supporting planes of the 108 sampled hull
patches in the capture. For the exterior of `POC-1`, it connected all
**80 patch witnesses** by **87** certified links across shared
hull edges. Each link follows its two supporting faces and clears all
atoms along every segment, including links that require a detour on a
face. The check found no link between different recorded openings.
This confirms the grouping of the 80 tested witnesses across the 66
hull planes. The subsequent global check also accounts for all
regions and openings on this input.

## Replay

The two Cartesian lattices propose paths with spacings of 0.5 and 0.4 Å.
The lattices use only centers and expanded radii. A source-center
barycentric certificate places every interior path vertex strictly
inside the hull. An independent exact check verifies each full path
segment against every expanded atomic sphere. The final ray follows
the normal of a verified supporting face. The routes do not use arcs
from either detector's region graph.

Use the stock Rust clipper and pinned OpenCASTp source from the
[original molecular panel](../provider_comparison.md#evidence-and-replay).
With both on `PYTHONPATH`, run

    python -m devtools.benchlab.molecular_exit_comparison

The stock clipper hash used here starts with `dc1b57e0`. The complete
run used a single worker and about 474 MiB of peak resident memory.

{download}`Exact mouth, hull and route evidence <exit_comparison_v1.json.gz>`
