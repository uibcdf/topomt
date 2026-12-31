# Two polar openings close in turn

Can the same space appear as a channel, a pocket and a void? Start
with a 10 Å spherical wall, remove caps with half-angles of 35° toward
positive y and 25° toward negative y, then perturb the coordinates
by 0.1 Å Gaussian noise. The resulting wall contains 89 argon sites.
Increase only the radius of the probe.

## Which opening closes first?

| Probe radius (Å) | Exit near −y | Exit near +y | Origin | Public parent |
| ---: | --- | --- | --- | --- |
| 1.400000 | Open | Open | Free | `Channel` |
| 2.999115 | Open | Open | Free | `Channel` |
| 2.999116 | Closed | Open | Free | `Pocket` |
| 4.156217 | Closed | Open | Free | `Pocket` |
| 4.156218 | Closed | Closed | Free | `Void` |
| 7.901361 | Closed | Closed | Excluded | None |

At 1.4 Å the two reference positions have y coordinates near −8.67
and 7.96 Å. DFND links nine free face patches to two `Mouth`
children. The wet tetrahedra have 33 supporting atoms. All 89
sites bound the free space.

At the first closure the number of local free regions stays at
29. At the second it stays at 11. Each time a single interior
component survives, while its communication with the exterior
changes. The last possible center disappears between 7.901360
and 7.901361 Å.

Compare the [35° and 10° cap pair](../two_openings_pinhole/index.md).
At 1.4 Å only its wider opening remains. The contrast highlights the
effect of the small cap and the discrete arrangement of retained sites.

## Reproduce this case

Use the {download}`frozen PDB <../../../../../topomt/data/synthetic/two_openings_open.pdb>`
with the [shared shell protocol](../shell_comparison.md#repeat-the-point-query).
The {download}`reference and DFND observations <reference_v1.json>`
include the model hashes, exact thresholds, opening witnesses, atom lists
and graph checks for each row.
