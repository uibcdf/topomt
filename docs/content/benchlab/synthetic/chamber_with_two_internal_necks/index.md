# A chamber with two internal constrictions

This four-mouth channel has an extended central chamber on the east
side. Four atoms in the vertical wall pairs at 2.5 and 5 Å from the
center have reduced radii. Both planes still constrict the passage.
The east window of the chamber is at 7.5 Å, and the east mouth sits
at 10 Å. The 108 atoms keep their source IDs and coordinates from the
long-arm chamber.

The [registered study](protocol.md) varies the start used to compute
the first preceding-span mean. The threshold stays at half the mean
and all refined constriction intervals stay fixed at each station
grid. The test separates the influence of the chosen start from the
geometric role of the internal constrictions.

The verifier integrates disjoint slabs between the proposed starts.
Adding those volumes to the original estimate includes more space
toward the chamber center. Subtracting them moves the start toward
the first constriction. In both cases the new length determines the
mean area, and the exact outward volume bounds carry through the
comparison.

## Changing the start can move the boundary

The table reports all nine east arms on three station grids. Within
each system, the grids give the same decision at any given start.
Distances are measured outward from the supplied chamber center.

| First span starts at (Å) | Matched windows | Misplaced windows | Unresolved |
| ---: | ---: | ---: | ---: |
| 0 | 21 | 6 | 0 |
| 0.625 | 21 | 6 | 0 |
| 1.25 | 27 | 0 | 0 |
| 1.875 | 6 | 18 | 3 |

In the new chamber the first constriction has **1.484–1.525 Å²**
of accessible area. Starting at the center gives a preceding mean
of about 3.858 Å². Half of that admits the first internal constriction
at 2.5 Å. At the original 1.25 Å start, the mean is about 2.550 Å².
The rule then skips the internal constrictions at 2.5 and 5 Å and
returns the reference window at 7.5 Å. The moved-neck control also
selects too early at the two starts closest to the center.

The first-constriction area bounds and first-span means are identical
in the moved-neck control and in the new case at all four starts.
Their true east windows are at 5 and 7.5 Å. This local measurement sees
the same support near the first constriction even though the chamber
extends farther in one case.

At 1.875 Å the first span is short enough to make the rule skip valid
windows in six controls. Requiring agreement across all four starts
withholds every comparison in this panel. The factor of one half and
the original start still work on these geometries. The start requires
an independent physical justification before the same rule can be
applied to a new chamber. [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

## Physical continuity across both internal constrictions

At 0.9375 Å the independent topology check and the strict Python DFN
find one open component with four mouths. The central reference box
has four windows. The east window at 7.5 Å has an exact axial
contact threshold of 1.25 Å.

At **1.26953125 Å**, a continuous piecewise-linear path from the
center reaches 5.625 Å east of it, passing both internal constrictions.
At the same probe the complete east-window plane is covered by the
expanded atoms. The exact all-atom checker places the center and the
path endpoint in the same closed region of the full hull. This
independently establishes that both constrictions are internal to the
surviving chamber for this probe.

At the larger probe the verifier and strict DFN find six closed
components in the hull. All 56 native local-region witnesses match
the independent components. The component containing the center and
path endpoint accounts for 31 of those witnesses, all inside the
registered chamber box.

The [radius-dependent comparison](../chamber_with_wide_window_and_distal_neck/index.md)
tests this cut alongside arms where the mouth closes first at a distal
constriction and where the chamber window remains open at the same
probe radius.

[Inspect the anchor sweep in Jupyter](inspect.ipynb).
{download}`Exact model <model_v1.json>` ·
{download}`Start sweep and verified slab volumes <predictions_v1.json.gz>` ·
{download}`Independent geometry and window scores <evaluation_v1.json.gz>`

Re-run both stages from the repository root.

```sh
python -m devtools.benchlab.chamber_anchor_sensitivity predictions.json.gz
python -m devtools.benchlab.chamber_anchor_sensitivity evaluation.json.gz --evaluate predictions.json.gz
```

```{toctree}
:hidden:

protocol
inspect
```
