# One polar opening

Where does a larger probe lose access to the exterior? Remove a cap
with a 30° half-angle toward positive y from a 10 Å sphere. The
96 remaining argon sites use a nominal spacing of 3.5 Å and a
coordinate jitter of 0.1 Å. A probe of radius 1.4 Å should find
a way out near the removed cap. The rest of the wall could also leak.

## Test the entire surface

| Probe radius (Å) | Openings | Access from the origin | Public result |
| ---: | ---: | --- | --- |
| 1.400000 | 1 | Open | `Pocket` and one `Mouth` |
| 3.576222 | 1 | Open | `Pocket` and one `Mouth` |
| 3.576223 | 0 | Enclosed | `Void` |
| 7.916401 | 0 | Excluded | No wet feature |

The independent surface partition gives one opening at 1.4 Å.
DFND groups three free face patches into that mouth. Its widest
checked position lies near y = 8.34 Å. The same position remains
accessible at 3.576222 Å. Just above closure, the 12 local free
regions remain connected inside the shell. Its last admissible
center disappears between 7.916400 and 7.916401 Å.

At 1.4 Å, 24 atoms support the wet tetrahedra and 96 contribute to
the wall. The 229 dry tetrahedra form one face-connected component.

Compare the [shell without a cap cut](../hollow_sphere_void/index.md)
and the [two-cap shell](../two_openings_open/index.md). They have
the same nominal radius and different escape thresholds.

## Reproduce this case

Use the {download}`frozen PDB <../../../../../topomt/data/synthetic/hollow_sphere_pocket.pdb>`
with the [shared shell protocol](../shell_comparison.md#repeat-the-point-query).
The {download}`reference and DFND observations <reference_v1.json>`
include the model hashes, exact thresholds, opening witnesses, atom lists
and graph checks for each row.
