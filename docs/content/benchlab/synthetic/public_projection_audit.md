# What the synthetic measurements become in Topography

The window and wall controls give twelve profiles with explicit
physical references. This audit follows each tested query into the
public registry. On the window pair it uses the exact registered
coordinates and atom radii and the DFND-to-Topography adapter. The wall
profiles use the molecular entry point.

## Window and chamber controls

| Geometry and probe (Å) | Independently checked regions / exterior openings | Strict public result | Local-capacity public result |
| --- | ---: | --- | --- |
| Straight, 0.9375 | 1 / 4 | 1 Channel, 4 Mouth | 1 Channel, 4 Mouth |
| Straight, 1.328125 | 8 / 0 | 8 Void | 8 Void |
| Straight, 1.40625 | 8 / 0 | 8 Void | 8 Void |
| Displaced, 0.9375 | 3 / 4 | 1 Channel, 4 Mouth, 2 Void | 1 Channel, 4 Mouth, 2 Void |
| Displaced, 1.328125 | 9 / 0 | 9 Void | 8 Void, 1 Percolating |
| Displaced, 1.40625 | 7 / 0 | 7 Void | 7 Void |

The four mouths at the offset open cut link to the channel. The
two small voids keep separate support and source IDs. Chamber lineage
tracks the independent sealed interior at both larger radii. The
test of its open boundary found a misclassified interior region.
Public `Channel`, `Mouth` and `Void` objects describe the verified
whole components and openings at their own probe radius.
[Offset-window experiment and lineage scores](chamber_with_four_windows/offset_window.md)

## Local walls and physical openings

| Geometry and probes (Å) | Physical openings | Stations with a local exit | Strict public result at each listed probe |
| --- | ---: | ---: | --- |
| Narrow tube, 1.2 and 1.4 | 2 | 0 / 7 | 1 Channel, 2 Mouth |
| Surface groove, 1.4 and 2.2 | 1 | 7 / 7 | 1 Pocket, 1 Mouth |
| Regular lattice, 0.4 | 49 | 7 / 7 | 1 Percolating, zero Mouth |
| Displaced lattice, 0.4 | 49 | 7 / 7 | 1 Channel, 49 Mouth |

The tube's independent wall cover extends across the padded central
interval. The groove's upward exit holds through the full certified prism.
The seven cube stations establish local exposure on the tested transects.
Their 49 openings remain individually recoverable on the strict graph
with an owner and contributing patches. The groove's `Pocket` label gives
its one-opening topology. The cube labels use the carrier-wall rule.
[Wall and local exit measurements](local_exits_and_walls.md)

Each audit checks region IDs, support keys and source keys. Each
promoted mouth has a matching physical opening and a reciprocal parent
link. On the tube, the molecular reader assigns a radius one binary64
step above the independent survey. The two models have their own
stored identities. Both reproduce the two terminal openings on the
respective models.

The Python and Rust audit outputs agree. The saved receipt retains both
connectivity policies for the window pair, and the matched native and
public counts for the wall controls.
{download}`Twelve-profile audit <artifacts/public_projection_audit_v1.json>`

Run the following from the checkout with both strict backends to reproduce
the receipt in a private output directory.

```bash
out=$(mktemp -d)
python -m devtools.benchlab.public_projection_audit "$out/audit.json"
cmp "$out/audit.json" docs/content/benchlab/synthetic/artifacts/public_projection_audit_v1.json
```
