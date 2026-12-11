# Local extinction and the order of connection loss

The [open chamber case](index.md) leaves three almost entirely interior
regions outside the frozen selection. The [registered refinement](event_resolution_protocol.md)
tracked each region's occupancy and its two connections separately.
It also followed their adjacent exterior controls. Python and Rust
agreed on 26 additional cuts. The width of each finite bracket is
2⁻²⁰ nm, or about 0.00000954 Å.

| Interior region | Survival, chamber and competing access share this bracket (Å) | Exterior control | Control loses chamber access (Å) |
| ---: | ---: | ---: | ---: |
| 18 | 1.211547852–1.211557388 | 28 | 1.211242676–1.211252213 |
| 43 | 1.249990463–1.250000000 | 46 | 1.249990463–1.250000000 |
| 45 | 1.249990463–1.250000000 | 47 | 1.249990463–1.250000000 |

The exterior regions retain competing access through the upper
radius of the original sweep. None of the three interior regions
has a sampled interval of chamber-only access. The shared brackets
leave the exact order of events inside each interval unresolved.
Independent checks within the carrier tetrahedra confirm that
each target still has one free descendant at the lower bound and
that its tetrahedron is entirely excluded at the upper bound.
The values in the table are rounded for display.

## What the routes show before extinction

At **1.2112522125 Å** the all-atom hull check confirms that exterior
region 28 reaches only competing seeds. Interior region 18 remains
in a component that reaches both seed sets. The direct face between
18 and 28, formed by atoms 32, 35 and 37, becomes impermeable in the
earlier bracket for 28. The independent face check finds one
free patch at its lower bound and none at its upper bound.

At the last passing occupancy cut, the shortest route from 18 to
the chamber is the direct transition to region 21. The shortest route
to a competitor starts through that same face and continues through
21, 20, 16 and 17 to region 4. The graph has no route from 18 to
the competing seeds that avoids chamber seeds. As a result, the
connection to competing seeds outlasts the direct outward route
and ends in the same bracket as the inward route.

Regions 43 and 45 each keep a direct face to chamber region 41 and
a direct face to their respective exterior controls 46 and 47.
Both faces in each pair are independently permeable at the last
passing cut and impermeable at the first absent cut. Those direct
bottlenecks lie in the respective occupancy brackets. Each route is
a single transition, so it cannot be interpreted as a detour
through the other side's seeds.

Tracing routes that avoid the opposite seeds can distinguish
region 18 on this case. Regions 43 and 45 retain direct reachability
to both sides while they exist. This evidence supports reporting
direct, indirect and censored connection limits as descriptors.
Assigning all three regions to the chamber still needs additional
evidence about the open boundary. The original rule and reference
remain available for comparison in [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179).

{download}`Native event intervals <events_v1.json.gz>` · {download}`Independent occupancy, face and route checks <event_reference_v1.json.gz>`

```{toctree}
:hidden:

event_resolution_protocol
```
