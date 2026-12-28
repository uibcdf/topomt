# Can one tightest throat hide a third chamber?

Yes. Two of these tubes have the same limiting passage at
**x = 0.625 Å**. A probe of radius 1.5625 Å closes that passage in
both. In one tube the closure separates two rooms. In the other it
leaves two rooms on the left still communicating through a wider
throat. A second closure reveals the room between the two throats.

## Three channels at the same probe

Each tube starts with a 1.5234375 Å probe and two open ends.
The wall atoms lie on rectangular rings. The west and east ends are
at −2.5 and 3.125 Å. Every tube has the same ring at 0.625 Å.
We add a second interior ring at −0.625 Å in two of them.

| Tube | Radius that closes the added passage (Å) | Radius that closes the original passage (Å) | Capacity peaks |
| --- | ---: | ---: | ---: |
| Single throat | — | 1.5625 | 2 |
| Tied throats | 1.5625 | 1.5625 | 3 |
| Unequal throats | 1.6015625 | 1.5625 | 3 |

At each ring the four atom centers are 3.125 Å from the axis.
Subtract the atomic radius to obtain the limiting probe radius at
the center of that section. Every other point in the section lies
closer to at least one of the four atoms. The remaining rings leave
the center clear at this limit. The [protocol](rectangular_throats_protocol.md)
also bounds the distance to the atoms along every side of the tube.
There is no lateral escape.

Every path between neighboring rooms crosses their shared ring plane.
The axis achieves the largest possible clearance in every transverse
section. Between rings, clearance rises away from one ring until the
next ring becomes limiting and clearance falls. This gives one peak
between successive rings. We can therefore identify each interior
throat before computing the DFN.

## Which rooms get their own IDs?

We cut perpendicular to the axis at every certified interior throat.
Each entry below measures the connected space for **probe centers**
at the starting radius. The independent checker integrates each
room in a separate box, retaining all atoms. The joint DFND partition
reproduces the volumes and their sum agrees with the intact Channel.

| Tube | West room (Å³) | Middle room (Å³) | East room (Å³) |
| --- | ---: | ---: | ---: |
| Single throat | 0.894138 | — | 0.298936 |
| Tied throats | 0.147259 | 0.021048 | 0.298936 |
| Unequal throats | 0.189313 | 0.035767 | 0.298936 |

**One throat.** The single interior minimum separates the two peaks
and each side has one original Mouth. The shared portal has a free
area of 0.00639434 Å². Registering the rooms on `CHA-1` gives
`CHM-1` and `CHM-2`. Each `part_of` relation keeps the parent, its
own terminal mouth, the shared portal and the volume on that side.
The same IDs and relations survive saving, restoring and repeating
registration under a different length unit. Atoms 4–7 line both
chambers. The [atom roles](chamber_atom_roles.md) distinguish that
shared wall from the atoms supporting the mesh.

| Child | Terminal mouth | Lining atoms | Probe-center wall (Å²) | Contactable atomic surface (Å²) |
| --- | --- | --- | ---: | ---: |
| `CHM-1` | `MOU-1` | 0–7 | 6.71068 | 1.67466 |
| `CHM-2` | `MOU-2` | 4–11 | 3.33377 | 0.84355 |

**Two throats.** In the unequal tube the added portal has about
four times the area of the original one, 0.02573204 Å². Choosing
only the tighter section would combine the west and middle rooms.
The two-child operation declines both three-room tubes. The middle
room can still be measured on its parent between the two certified
sections. This gives one extent for the supplied pair of cuts.
It does not register a new topographic feature.

## Read the result from a Channel

Start with the captured `topo` and the Channel's `feature_id` at
the starting probe. The example uses the x axis of these fixtures.
For three rooms we use the middle peak as an interior point and the
two measured throat positions as the windows. To measure every room
in one call, use the [ordered chain](axial_chain.md#follow-the-central-passage).

```{code-block} python
from fractions import Fraction

from topomt import pyunitwizard as puw

profile = topo.get_feature_axial_capacity(feature_id, include_chambers=True)
if profile['chambers']['status'] == 'resolved':
    children = topo.register_axial_chambers(feature_id)
    for child_id in children:
        (link,) = topo.get_part_of_relations(child_id)
        print(child_id, link.parent_id, link.mouth_id, link.volume_interval_nm3)
elif profile['status'] == 'resolved' and len(profile['throats']) == 2:
    center = puw.quantity(list(map(Fraction, profile['cores'][1]['witness_nm'])), 'nm')
    cuts = [
        (puw.quantity(list(map(Fraction, t['position_nm'])), 'nm'), (1, 0, 0))
        for t in profile['throats']
    ]
    middle = topo.evaluate_feature_chamber(
        feature_id, center, {'both': cuts}, include_volumes=True
    )
    if middle['extent_status'] == 'single_extent':
        print(middle['extents'][0]['volume_interval'])
```

## When does the middle room disappear?

The table follows the finite components from west to east. Each row
comes from a fresh capture. A **Pocket** has one exterior opening
here, a **Void** has none. The names describe the entire components
at that radius. The chamber IDs above belong to the initial capture.

| Probe radius (Å) | Single throat | Tied throats | Unequal throats |
| ---: | --- | --- | --- |
| 1.5234375 | Channel | Channel | Channel |
| 1.5625 | Pocket, Pocket | Pocket, Void, Pocket | Pocket, Pocket |
| 1.6015625 | Pocket, Void | Pocket, Void, Void | Pocket, Void, Void |
| **1.640625** | Void, Void | Void, Void | **Void, Void, Void** |
| 1.6796875 | Void, Void | Void, Void | Void, Void |

The highlighted row shows why testing the midpoint alone can miss
a room. At this radius both four-ring tubes exclude the midpoint.
In the unequal tube a small interval to its west still fits the
probe. In units of 1/256 nm, the expanded radii at the two interior
rings are 81 and 82. Their centers are 80 units from the axis.
The surviving axial interval satisfies

```{math}
-16+\sqrt{81^2-80^2}<x<16-\sqrt{82^2-80^2}.
```

It contains −3 and excludes 0. The terminal atoms clear this interval.
For tied throats both expanded radii are 82, leaving no such interval.
The all-atom checker distinguishes loss of fit at one point from the
disappearance of the whole middle component.

The example supports a particular definition of the chamber boundary
for these axial tubes. On the [staggered four-outlet Channel](../chamber_with_four_windows/staggered_window.md)
several cuts retain the same outlet assignments while changing the
measured extent.

## Check the threshold itself

We compared 19 captures across the three tubes. Alongside the five
tabulated probes, each tube includes the largest binary64 value
in nm strictly below the radius that closes each distinct interior
passage. The unequal tube has two such additional probes.

For example, the capacity query tests passage at
`0.15624999999999997` nm and separation at `0.15625000000000003` nm.
The separate sweep checks the intervening value `0.15625` nm itself.
At equality the sphere touches the ring and passage is closed.

The two strict backends on the SciPy/Qhull mesh agreed on the wet
and dry graphs, outlet assignments and public families. The
all-atom validator checked the connected regions and their outlets
at each radius. For the clipped volumes and internal areas, the
independent and DFND intervals overlap. Individual interval widths
are at most 0.000001 Å³ and 0.0000000001 Å² respectively.

## Reproduce the checks

Use a source checkout and fresh output paths. The first command
recomputes the independent reference. The second reads the frozen
reference from BenchLab. Set `dfn_clip` to the compiled TopoMT Rust
clipping library. The tests check the reference replay and the
example above.

```sh
python -m devtools.benchlab.rectangular_throats reference.json.gz
python -m devtools.benchlab.rectangular_registration results.json.gz --rust-library "$dfn_clip"
python -m pytest --receptor=llm tests/test_rectangular_throats.py
```

{download}`Independent reference <rectangular_throats_reference_v1.json.gz>` ·
{download}`DFND and Topography checks <rectangular_throats_dfnd_v1.json.gz>` ·
[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[TopoMT #38](https://git.uibcdf.org/MolI/topomt/issues/38)

```{toctree}
:hidden:

rectangular_throats_protocol
```
