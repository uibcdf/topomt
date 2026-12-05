# Cryptic chamber

Can the probe reach the neck of a chamber around a local obstruction? The frozen input samples a spherical chamber and a short neck toward positive y. It contains 88 argon atoms with radius 1.88 Å.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/flask_cryptic.pdb>`.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.0 | 2 | 2 | 2 `Pocket`, 2 `Mouth` |
| 1.4 | 2 | 0 | 2 `Void` |

At 1.0 Å the chamber center and the neck opening belong to the same region. The axial segment is obstructed, and the exact reference supplies a different piecewise-linear route to the mouth. There is a second, separate pocket with its own opening.

At 1.4 Å the center remains free and both regions are enclosed.

The [system notebook](system.ipynb) shows the reference geometry. The [DFND notebook](dfnd.ipynb) checks native and public receiving for both backends.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```
