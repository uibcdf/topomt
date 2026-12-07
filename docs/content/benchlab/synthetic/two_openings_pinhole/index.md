# Shell with unequal openings

Can a probe cross the smaller opening when the nominal polar axis is blocked? The 93-argon shell was sampled from a 10 Å sphere with caps of 35° and 10° removed toward positive and negative y.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/two_openings_pinhole.pdb>`.

The independent check enumerates the regions and connected openings on the frozen center hull. Direct tests from the origin to both polar hull points compare axial access with the full opening partition.

| Probe (Å) | Free regions | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1 | 1 | 2 | 1 `Channel`, 2 `Mouth` |
| 1.4 | 1 | 1 | 1 `Pocket`, 1 `Mouth` |

At 1.0 Å one region reaches two openings. The small-cap opening lies off axis near the negative-y pole. Its checked representative has coordinates approximately (0.94, −9.46, −0.30) Å. At 1.4 Å only the broad opening survives.

The segment through the large cap is clear at both radii and the small-cap axis is blocked at both. The independent partition locates the extra exit at the smaller radius.

Starting from the origin, both strict DFND backends identify the broad
opening at both probes. At 1.0 Å the off-axis reference point belongs to a
second reachable opening. At 1.4 Å a probe centered at that same point
overlaps an atom. Tracking the same two hull positions lets us tell which
mouth the interior still reaches.

The [system notebook](system.ipynb) shows the independent geometry. The [DFND notebook](dfnd.ipynb) checks the native graph and public features.
{download}`Reference summary <reference_v1.json>`.

```{toctree}
:hidden:

system
dfnd
```
