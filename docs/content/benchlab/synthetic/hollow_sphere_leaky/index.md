# A shell with 77 leaks

How many ways out can a single chamber have? Here a probe of radius
1 Å can pass through **77 separate openings**, all connected through
the same interior. A probe of radius 1.8 Å fits at the center but
cannot leave.

The 89 argon sites sample a nominal 12 Å sphere with a target spacing
of 4.5 Å and 0.1 Å coordinate jitter. There are no designed holes.
Count connected free patches on the entire hull, including the gaps
away from the poles.

## Follow a tightening wall

| Probe radius (Å) | Free face patches | Openings | Dry components | Public parent |
| ---: | ---: | ---: | ---: | --- |
| 1.000000 | 132 | 77 | 9 | `Channel` |
| 1.400000 | 5 | 4 | 2 | `Channel` |
| 1.671142 | 1 | 1 | 1 | `Pocket` |
| 1.671143 | 0 | 0 | 1 | `Void` |
| 1.800000 | 0 | 0 | 1 | `Void` |
| 9.949295 | 0 | 0 | 1 | None |

At 1.4 Å the four openings trace back to just **three** of the
earlier openings. Two interior points of the new apertures, near
y = −11.22 and −10.84 Å, share an earlier mouth. This distinction
would be lost by subtracting the two counts.

The last gap is near y = 11.28 Å. At 1.8 Å the wet component
has 27 supporting atoms and 89 wall atoms. At 9.949295 Å even
the point of greatest clearance is excluded. The full-dimensional
dry graph still contains 250 cells.

`Channel` describes the communication with several openings here.
Its shape is a chamber with a porous wall. A model of 77 tubular
arms would require independent evidence. Compare the
[deliberate pair of openings](../two_openings_open/index.md).

## Reproduce this case

Use the {download}`frozen PDB <../../../../../topomt/data/synthetic/hollow_sphere_leaky.pdb>`
with the [shared shell protocol](../shell_comparison.md#repeat-the-point-query).
The {download}`reference and DFND observations <reference_v1.json>`
include the model hashes, exact thresholds, opening witnesses, atom lists
and graph checks for each row.
