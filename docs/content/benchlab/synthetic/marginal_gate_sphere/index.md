# Shell near an opening threshold

Can two openings remain accessible after the paths between them close?
This catalog shell has 86 argon atoms of radius 1.88 Å. The three profiles
use exactly the same atom centers, radii and center hull.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/pathological_marginal_gate_sphere.pdb>`.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.4 | 1 | 2 | One `Channel` with two `Mouth` children |
| 1.4492 | 2 | 2 | Two `Pocket` features, each with one `Mouth` |
| 1.4493 | 1 | 1 | One `Pocket` with one `Mouth` |

With equal atomic radii, the power-cell geometry stays fixed as the probe
radius changes. The exact certificate gives the available hull vertices of
each opening. On a clipped face of a cell, the squared distance to the
owning atom is convex and attains a maximum at a vertex. The smaller
opening closes near 1.44925443 Å. The exact squared-distance threshold lies
strictly between the two tested radii when they are converted to the received
binary64 model.

The center remains free throughout. At 1.4492 Å, the other opening is still
accessible from a small region that has separated from the center. At
1.4493 Å that region and its opening disappear. Increasing probe size can
therefore split a connected region before its smaller parts vanish.

The [system notebook](system.ipynb) locates the certified openings and shows
the numerical bracket. The [DFND notebook](dfnd.ipynb) checks the agreement
in Python and Rust and verifies each mouth's parent as the shell passes
through the two tested transitions.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```
