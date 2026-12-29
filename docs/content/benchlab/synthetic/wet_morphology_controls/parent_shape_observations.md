# Read local shape evidence from its Topography parent

The [local shape study](local_shape_and_closure.md) and the
[fold and roof study](folded_and_covered_transfer.md) supply measurements
on different parts of an open feature. This prototype checks how a
reader can recover that evidence from a captured `Pocket`, including
after saving and reloading the capture.

## Bind the measured support to the capture

Start with a parent feature ID and resolve its public spatial support
and the supported mouth. A trusted BenchLab evidence record uses the
source occurrence, geometry and result keys, probe radius, and support
keys for both the parent and mouth. The reader uses the current
registered display IDs when returning the record. It measures the
saved polylines again with `Topography.get_feature_route_clearance`,
using their original Cartesian coordinates and the active quantity
policy. The recorded atom indices refer to the original input.
Opening carrier atoms and atoms limiting a checked route have
separate fields.

An admitted shape or an unresolved interval lives on a local support.
The stepped and transitional controls reconstruct the observed
intervals on the original interior course. The shape calculations
use the corresponding wall measurements, with depth measured from
the mouth plane and width at half depth. The folded control uses a
retained course on a documented carrier. The roofed control has a
measurement at one station, with floor distance and transverse
width at that station. Its escape route is stored separately.

| Control | What the reader recovers |
| --- | --- |
| Stepped floor | A mixed parent summary, a 14.42 Å groove-like run, an 11.80 Å cleft-like run and the unresolved intervals. The two admitted runs are separated by 0.86 Å of unresolved course. |
| Transitional cut | An unresolved shape over the selected course. The individual depth and width intervals and the reasons for abstention remain available. |
| Folded corner | A checked interior course with an unresolved transverse width. The record states its retained extent and the length of the original course. |
| Partly covered groove | Bounded dimensions at the sampled station, a blocked direct upward route, and a checked detour ending at the original mouth. One station gives insufficient extent to assign it a local shape. |

The [shape and escape study](shape_and_escape.md) follows the
stepped floor and the unresolved transition across seven radii.
It checks when a probe loses the direct exit, every exit or the
ability to fit at its original position.
The [fold and roof study](fold_and_roof_escape.md) follows the other
two controls. It distinguishes a blocked straight path from loss of
all exits and locates two separate voids under one roof.

## Check identity through save, readback and rename

For each control, save the captured `Topography` and its companion
evidence in a trusted local Python snapshot. Reload with pm as the
active length policy and rebuild route quantities from exact nm
coordinates. Parent and mouth support, measured bounds and route
limits must agree. Rename both features in the restored registry
and read the same evidence using their new display IDs.

The stepped floor also checks two ways in which the display ID can
be misleading. A fresh capture of the same geometry has the same
result key and another input occurrence. A new probe radius on the
same source retains the occurrence and changes the result key. The
reader rejects both bindings. The checked live evidence includes
the original occurrence ID. The versioned receipt leaves that
run-specific ID out of its reproducible report.

A live registry check also rejects a mismatched mouth support
and verifies that edits to a returned observation affect only
that detached record.

## Replay

```bash
python -m devtools.benchlab.parent_shape_observations /tmp/parent_shape_observations_v1.json.gz
```

The {download}`frozen receipt <parent_shape_observations_v1.json.gz>`
records the resolved kinds of support, local observations, route
evidence, source receipt digests and lifecycle checks. The Python
prototype in BenchLab uses SciPy/Qhull and the strict DFND Python
backend with one worker. The companion evidence and Python save
check describe this experiment. A public shape reader still needs
its proposed contract reviewed under
[#178](https://git.uibcdf.org/MolI/topomt/issues/178).
