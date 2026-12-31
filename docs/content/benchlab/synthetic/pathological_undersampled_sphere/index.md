# A sparsely sampled spherical wall

A catalogue entry once flagged this shell as a failure because its
intended cavity appeared as a channel. Does the stored geometry
actually enclose a probe of radius 1.4 Å?

Compare two 10 Å spheres with no cap removed. Both use argon sites
of radius 1.88 Å, Fibonacci sampling and 0.1 Å coordinate jitter.
Changing the nominal spacing from 3.5 to 4.6 Å reduces the site count
from 103 to 59 and changes the placement of the sites.

## Test the gaps

| Probe radius (Å) | Free regions | Openings | Public parent |
| ---: | ---: | ---: | --- |
| 1.400000 | 1 | 3 | `Channel` |
| 1.726640 | 1 | 1 | `Pocket` |
| 1.726641 | 1 | 0 | `Void` |
| 7.985607 | 0 | 0 | None |

At 1.4 Å the independent reference finds three distinct exits. One
lies toward positive y and two toward negative y. DFND recovers all
three, with one `Mouth` per exit. The 80 local free regions belong
to one component. The 85 dry tetrahedra fall into six components.
Only 39 sites support the wet tetrahedra. All 59 form the wall.

The [denser shell](../hollow_sphere_void/index.md) has already sealed
at this probe size. In the sparse shell the last opening survives
until a radius between 1.726640 and 1.726641 Å. The original warning
is useful when designing a synthetic wall. The measured exits explain
the strict topological family on this particular input.

## Reproduce this case

Use the {download}`frozen PDB <../../../../../topomt/data/synthetic/pathological_undersampled_sphere.pdb>`
with the [shared shell protocol](../shell_comparison.md#repeat-the-point-query).
The {download}`reference and DFND observations <reference_v1.json>`
include the model hashes, exact thresholds, opening witnesses, atom lists
and graph checks for each row.
