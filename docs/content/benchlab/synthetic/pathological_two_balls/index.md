# Gap between two solid balls

What does a pocket on a common center hull mean when the free space lies between two solid bodies? The 54 argon atoms sample two separate balls of nominal radius 6 Å with a nominal gap of 8 Å.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/pathological_two_balls.pdb>`.

The reference checks the gap center and the four hull intersections along ±y and ±z. The segments to all four points are tested for clearance. Opening ownership comes from the complete connected partition of the combined hull boundary.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.4 | 1 | 1 | 1 `Pocket`, 1 `Mouth` |
| 3.8 | 1 | 1 | 1 `Pocket`, 1 `Mouth` |

At both radii, four short segments connect the gap center to the four hull points. Those points all lie in one opening, which spans 17 supporting planes. Its one connected region receives the `Pocket` family.

That classification describes the region between the two balls within their joint observation hull. Analysis of a concavity on either individual body would use that body's own domain.

The [system notebook](system.ipynb) shows the exact reference observations. The [DFND notebook](dfnd.ipynb) checks the native graph and public features.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```
