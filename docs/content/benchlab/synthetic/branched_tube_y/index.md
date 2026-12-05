# Three-arm tube junction

Does DFND keep all three arms of a junction connected while distinguishing
other regions on the sampled wall? The catalog input uses 88 argon atoms of
radius 1.88 Å. The three nominal arms extend 11 Å from the origin, along
$+x$, $-x$ and $+y$. The surface sampling uses a nominal tube radius of 5 Å.
{download}`Frozen catalog PDB <../../../../../topomt/data/synthetic/branched_tube_y.pdb>`.

| Probe radius (Å) | Free regions in the center hull | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.4 | 7 | 9 | One three-mouth `Channel` and six one-mouth `Pocket` features |
| 2.4 | 1 | 3 | One three-mouth `Channel` |

For each probe, the checker identifies a strict free segment from the origin
to each of the three end openings. The complete partition shows that those
openings all belong to the same region. At 1.4 Å it also finds six disjoint
one-mouth regions. Their absence at 2.4 Å is part of the physical reference
for the larger probe.

The [system notebook](system.ipynb) shows the end witnesses and the other
region representatives. The [DFND notebook](dfnd.ipynb) checks the nine
openings at 1.4 Å and their assignment to the channel and pockets. At 2.4 Å
it verifies that the three remaining mouths have the same parent channel.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```
