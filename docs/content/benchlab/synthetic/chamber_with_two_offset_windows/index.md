# A chamber with two offset windows

Can the [connection-closure rule](../chamber_with_four_windows/closing_connections.md)
recover the open chamber when two apertures move and the wall atoms
have unequal radii? The four-window system has 108 atoms. Its east
window is displaced 0.390625 Å north and its west window is displaced
0.546875 Å south. One west window atom has radius 1.328125 Å.
The other atoms retain their parent radii and all source IDs are
preserved.

The [registered comparison](protocol.md) uses the original chamber box,
relocates the two aperture anchors and follows the same frozen rule
from 0.9375 Å to the first sealed cut. Python and Rust predictions were
frozen before the independent reference. The exact coordinates and
radii are available as a portable model in nm.

{download}`Construction parameters <input_v1.json>` · {download}`Atomic model <model_v1.json>` · {download}`Frozen predictions <predictions_v1.json.gz>`

## Physical reference

At 0.9375 Å the four paths from the center are free. The original
east and west axial points are obstructed, and the shifted paths reach
their respective mouths. The box contains one free component with
four windows. The full hull includes two separate sealed cavities
beside the four-mouth component. At both larger probes the central
box contains a single sealed cavity.

| Probe (Å) | Hull components | Exterior mouths | Central-box windows |
| ---: | ---: | ---: | ---: |
| 0.9375 | 3 | 4 | 4 |
| 1.328125 | 9 | 0 | 0 |
| 1.40625 | 6 | 0 | 0 |

Python and Rust agree on the open graph, the two closed cuts and the
41 cuts of the closure sweep. The independently located central void
matches the native lineage at both larger probes.

## Where the frozen rule falls short

The open selection has 15 connected regions. The sweep finds no
eligible addition and no touching intervals that trigger midpoint
refinement. The initial carrier calculation withholds a volume score
where a selected region shares a boundary-crossing tetrahedron with
an unselected region. The [regional bounds](region_bounds_protocol.md)
use independent local volume checks to enclose the missed and excess
volumes without changing the prediction.

| Selection or limit | Missed inside (Å³) | Included outside (Å³) | Total error (Å³) |
| --- | ---: | ---: | ---: |
| Original and refined supports | 0.119663–0.121225 | 0.012788 | 0.132451–0.134013 |
| Best connected whole-region error, bounded | | | 0.028831–0.030393 |

The table rounds for display. The saved intervals retain their full
outward bounds.

Adding regions 18, 43 and 45 gives a connected 18-region comparison
that bounds the optimum from above. The sum of each region's minimum
inclusion or exclusion cost gives the lower bound. The costs of
regions 2 and 3 still overlap. The three added regions together account
for approximately 0.103620 Å³ of chamber volume, with at most
$10^{-12}$ Å³ outside the box per region. Their contribution explains
most of the error of the frozen support.

| Missed region | Volume inside (Å³) | Loss of both connections and of the region, sampled bracket (Å) |
| ---: | ---: | ---: |
| 18 | 0.031421 | 1.210938–1.220703 |
| 43 | 0.036099 | 1.240234–1.250000 |
| 45 | 0.036099 | 1.240234–1.250000 |

For each of the three regions, both connections are last observed at
the same sampled cut, and the region is absent at the next cut. These
samples do not resolve the order within each interval. The registered
procedure therefore recovers the sealed chamber lineage and fails the
open-boundary transfer on this independent geometry. The public
chamber decision remains open in [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179).

The [event refinement](event_resolution.md) checks these intervals at
finer resolution and identifies the face transitions and detours that
remain before local extinction.

[Inspect the geometry and scores in Jupyter](inspect.ipynb).
{download}`Physical reference <reference_v1.json.gz>` · {download}`Original volume comparison <carrier_scores_v1.json.gz>` · {download}`Independent regional bounds <bounded_scores_v1.json.gz>`

The [boundary alternatives study](../branched_tube_y/boundary_alternatives.md#a-window-can-move-inside-its-plane)
checks how a recentered station changes an otherwise unavailable cut.

```{toctree}
:hidden:

protocol
region_bounds_protocol
event_resolution
inspect
```
