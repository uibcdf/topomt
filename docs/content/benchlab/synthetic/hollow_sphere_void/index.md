# A closed shell with an opening that splits

Can a larger probe find **more** openings in the same wall? It can.
A small loss of clearance across the middle of an opening leaves two
passable patches. The interior can still connect them.

This shell has 103 argon sites on a nominal 10 Å sphere. The builder
uses a Fibonacci distribution with a target spacing of 3.5 Å and
adds 0.1 Å Gaussian noise to each coordinate before export. No cap
was deliberately removed. Start at the origin and check the whole
hull for gaps between sites.

## Follow the two sides of a split

| Probe radius (Å) | Free regions | Openings | Public parent |
| ---: | ---: | ---: | --- |
| 0.729026 | 1 | 2 | `Channel` |
| 0.729027 | 1 | 3 | `Channel` |
| 0.912572 | 1 | 1 | `Pocket` |
| 0.912573 | 1 | 0 | `Void` |
| 1.400000 | 1 | 0 | `Void` |
| 7.942013 | 0 | 0 | None |

The first two queries both have **three free hull patches on individual
faces**. At the first radius two of them communicate across a common
edge. At the second they are separate. Probe centers in these two
openings have y coordinates near 9.30 and 9.48 Å. Looking up both
positions at the smaller radius recovers the same mouth. The opening
near y = −9.46 Å has its own predecessor. Counting free faces alone
would have missed the split.

The last gap closes between 0.912572 and 0.912573 Å. At the catalogue
radius of 1.4 Å, the center still fits inside the sealed shell. The
38 local free regions in DFND form a single connected `Void`. Only 22
atoms support its tetrahedra. All 103 atoms contribute to its wall.

[Reduce the number of sites to 59](../pathological_undersampled_sphere/index.md)
to see what happens at the same nominal radius, or
[remove a cap](../hollow_sphere_pocket/index.md) to create a broad opening.

## Reproduce this case

Use the {download}`frozen PDB <../../../../../topomt/data/synthetic/hollow_sphere_void.pdb>`
with the [shared shell protocol](../shell_comparison.md#repeat-the-point-query).
The {download}`reference and DFND observations <reference_v1.json>`
include the model hashes, exact thresholds, opening witnesses, atom lists
and graph checks for each row.
