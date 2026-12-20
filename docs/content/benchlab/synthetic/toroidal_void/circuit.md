# When a void loses a circuit

Imagine a small sphere trapped in a ring-shaped cavity. Can it travel
around the core and come back? If we enlarge it until it can no longer
get around, does the cavity split?

**Here the circuit disappears while the cavity remains connected.**
Immediately before and after the change, Topography reports one `Void`
without mouths. One permeable patch closes inside it.

```{figure} torus.png
:alt: A green polygon runs around the central atoms inside a block of translucent spheres.
:width: 620px

A circuit of the probe center viewed along the z axis in MolSysViewer.
The green line has a constant display radius of 0.35 Å. The
[notebook](inspect_circuit.ipynb) shows the space available to the probe.
```

## Two ways to find the way around

We specified the axis of the [original torus](index.md). Neither search
received the 48 points of the reference polygon or the identity of the
cavity containing it.

First, use the strict DFN. Follow the interior regions and the permeable
patches that connect them. Count each crossing of the positive x ray in
the xy projection with a sign for its direction. When a closed walk
crosses once each way, the two contributions cancel. A net count of one
means the walk goes around the axis once.

The DFN search finds the right cavity at 0.53 Å, `VOI-1` in this query.
Five straight lines between representative points along the first walk
would collide with atoms. The graph allows passage, but the sphere may
have to turn. To get a drawable curve, we repeated the search using only
clear segments, skipped coincident points and tested shortcuts.

Second, divide the center hull into cells by nearest atom. Follow their
edges and search for the greatest minimum clearance that still permits
a turn. Test every segment against every atom, even after shortening
the circuit. Both routes below wind once inside the same void.

| Circuit | Segments | Length (Å) | Limiting radius (Å) |
| --- | ---: | ---: | ---: |
| Original reference polygon | 48 | 37.6689 | 0.553239 |
| From DFN points and clear shortcuts | 8 | 42.5845 | 0.557875 |
| Widest winding circuit | 9 | 38.9809 | 1.029059 |

The shortest of these examples barely accommodates a 0.53 Å probe.
The green circuit takes another 1.31 Å of travel and provides much
more room. None of the searches proves a shortest possible length.

## One patch makes the difference

At the narrowest point of the green route a sphere of limiting size
would touch atoms 195, 196 and 226 simultaneously (indices start at
zero). Contact blocks passage. We tested the two adjacent machine
numbers on opposite sides of this limit. We give them in nm to preserve
the exact input to DFND.

| Probe radius (nm) | Interior DFN regions | Permeable patches | Public result | Turn around the axis |
| --- | ---: | ---: | --- | --- |
| 0.10290585797704202 | 84 | 113 | One `Void` | Possible |
| 0.10290585797704203 | 84 | 112 | One `Void` | Blocked |

Both the Python and Rust backends lose exactly one patch. Its triangle
has the same three atoms that limit the geometric circuit. The probe
can still reach the rest of the cavity by going the other way. It can
no longer complete a turn. Counting cavities or mouths alone misses
this change.

## Can the same two points still communicate?

Use the endpoints of segment five of the widest circuit, on either
side of the closing patch. Both points still accommodate the probe
after the change. Checking every segment against all atoms confirms
that only the direct segment closes. The rest of the loop gives a
continuous path between the same two points.

The minimum route returned by `Topography.get_point_passage()` crosses
3 DFN region boundaries just before closure and 43 just after it.
Virtually blocking the limiting patch at the smaller radius also
gives 43 crossings. At both radii the points belong to the same
`Void` in their respective result. Each hop count describes the
route in this mesh.

## How do we know there is no wider circuit?

The core axis is blocked by expanded atoms at 0.53 Å and remains
blocked for larger probes. Inside each nearest-atom cell, every free
point belongs to a convex piece reaching a free corner. A path can
be followed on clear cell edges while preserving its net turns around
the blocked axis. At the exact limiting clearance, every surviving
edge admits a consistent count of turns at its ends. These counts
cancel on every closed walk. The green route reaches precisely this
clearance, establishing the limit for this axis in the recorded model.

At 1.4 Å an independent check covers the entire half-plane through
the axis with expanded atoms. The strict DFN still has seven independent
graph cycles. None winds around this axis. Other kinds of loops would
need their own tests.

## Reproduce the study

Place the first five downloads together. The notebook checks the
covered axis and half-plane, full segments, signed turns and the
adjacent probe sizes. It reads the saved graph results and upper
bound. Reconstructing the graphs is a separate BenchLab experiment.

- {download}`Notebook <inspect_circuit.ipynb>`
- {download}`Original coordinates <../../../../../topomt/data/synthetic/pathological_toroidal_void.pdb>`
- {download}`Reference hull and probes <reference_v1.json>`
- {download}`Geometric search and coverage trees <circuit_v1.json.gz>`
- {download}`DFN route and adjacent probes <threshold_v1.json.gz>`
- {download}`DFN search and passage records at the original probes <circuit_dfn_v1.json.gz>`

```{toctree}
:hidden:

circuit_protocol
dfn_protocol
threshold_protocol
inspect_circuit
```
