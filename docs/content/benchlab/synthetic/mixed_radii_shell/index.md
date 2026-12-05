# Shell with mixed atomic radii

Can changing atomic radii alter the openings of a sampled wall with the
centers fixed? The original shell has 68 sites occupied by helium, neon,
argon, krypton and xenon. The paired input places argon at the exact same
centers and keeps the atom order. Both calculations use a 1.4 Å probe.
{download}`Mixed PDB <../../../../../topomt/data/synthetic/pathological_mixed_radii_shell.pdb>` ·
{download}`Uniform PDB <uniform.pdb>`.

| Radius assignment | Free regions | Hull openings | Public DFND |
| --- | ---: | ---: | --- |
| From element, 1.40 to 2.16 Å | 1 | 4 | One `Channel` with four `Mouth` children |
| Uniform argon, 1.88 Å | 1 | 1 | One `Pocket` with one `Mouth` |

The checker verifies the complete power-cell partition for each assignment.
Both inputs have the same center hull and strict all-atom contact policy.
Changing the radii alters the free points on the hull and hence the count
of openings incident to the region containing the shell center. The
ends of the six coordinate-axis rays are blocked in both models. The
verified openings lie elsewhere on the hull boundary.

The [system notebook](system.ipynb) shows the atom assignments and the
locations of the checked opening representatives. The [DFND notebook](dfnd.ipynb)
checks both sets of openings and their public parent features. Python and
Rust match the independent topology on both inputs.
{download}`Mixed reference <reference_v1.json>` ·
{download}`Uniform reference <uniform_reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```
