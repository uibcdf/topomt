# Two chambers across a thin partition

The builder removes sites inside two spheres of radius 4.5 Å centered
at x = −5 and +5 Å. Their nominal separation leaves a 1 Å partition.
With a 3 Å grid, it matters whether any row of atoms actually remains
between the cuts. Here 313 argon sites survive, including 49 near x = 0.

## Can the probe go around a blocked midpoint?

The two nominal chamber centers admit a 1.4 Å probe and the origin
is blocked. A detour would still have to cross the plane x = 0.
To check the whole plane within the hull, tile its enclosing yz
rectangle into seven rows and seven columns. Each tile has one atom
whose expanded sphere covers all four corners. Convexity covers
the entire tile. The greatest corner distance is below 2.442 Å,
well within the 3.28 Å exclusion radius.

| Landmark (Å) | Fit limit at this point (Å) | Registered parent | Best fit anywhere in that parent (Å) |
| --- | ---: | --- | ---: |
| (−5, 0, 0) | 2.7377 | `VOI-2` | 2.9493 |
| (+5, 0, 0) | 2.7182 | `VOI-1` | 2.8584 |

The plane proves separation. The full reference additionally rules
out exits and further free regions. DFND groups 55 local regions into
these two enclosed parents. Each has 31 wall sites in the independent
reference. Their wet tetrahedra use 15 and 20 support atoms respectively.
The [three walls](../onion_shells_3/index.md) give an example where
two barriers coexist with more than three interiors.

## Reproduce this case

Download the {download}`frozen PDB <../../../../../topomt/data/synthetic/two_chambers_septum.pdb>`
and the {download}`reference and DFND observations <reference_v1.json>`.
Use the [shared protocol](../layer_comparison.md) with the probe
radius above. The receipt records the exact witness positions in nm,
the model and proof hashes, the opening assignments and the wet
and dry graph checks.
