# A star with a blocked center

Can five radial cuts in a block make one connected star-shaped
cavity? Try placing a 1.4 Å probe at the origin first. **It overlaps
an atom.** Shifting the center by just 1 Å along both x and y puts
the same probe inside an enclosed region.

The block starts on a 3 Å grid. The builder removes sites inside a
nominal 3 Å core and five 7 Å arms of radius 2 Å in the xy plane.
It perturbs the remaining 500 argon sites before export. The cut
describes which sites were removed. The surviving atoms determine
where a probe can move.

## Search beyond the nominal center

| Position (Å) | Limiting probe radius, approximately (Å) | Result at 1.4 Å |
| --- | ---: | --- |
| (0, 0, 0) | 1.0837 | Blocked |
| (1, 1, 0) | 1.6196 | `VOI-1` |
| Five samples about 5 Å along the arms | 0.0067–0.6404 | All blocked |

The whole-hull reference finds four disconnected interiors and zero
exits. DFND groups 20 local regions into four `Void` objects. The
largest probe that fits in any of them has a radius of about 1.84143 Å,
near (0.96, 0.82, 0.31) Å in `VOI-1`. The other three have limits near
1.46212, 1.42443 and 1.40540 Å.

The five samples alone cannot rule out a route along another part
of an arm. The complete partition establishes the four-region count.
It gives no basis for assigning one branch to each nominal arm.
Compare the [two chambers](../two_chambers_septum/index.md), where
the intended separation survives sampling.

## Reproduce this case

Download the {download}`frozen PDB <../../../../../topomt/data/synthetic/pathological_star_void.pdb>`
and the {download}`reference and DFND observations <reference_v1.json>`.
Use the [shared protocol](../layer_comparison.md) with the probe
radius above. The receipt records the exact witness positions in nm,
the model and proof hashes, the opening assignments and the wet
and dry graph checks.
