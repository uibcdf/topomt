# Where do the two interior chambers meet?

Follow a probe of radius **1.5234375 Å** through a straight channel
with two mouths. It can pass through four rooms in sequence. The two
middle rooms have no direct opening to the exterior. We can tell them
apart by the passages on each side and measure their volumes while the
whole channel is still connected.

## Four rooms on one Channel

Five rectangular rings of four atoms surround the axis. We fixed
the [geometry and predictions](axial_chain_protocol.md) before running
the independent checker or DFND. The three interior rings define
three throats. Cutting the free patch at each throat gives the
following volumes for the **center** of the probe.

| Room in axial order | Direct exterior opening | Interior portals | Volume (Å³) |
| --- | --- | --- | ---: |
| A | West | 0 | 0.189313 |
| B | None | 0 and 1 | 0.107678 |
| C | None | 1 and 2 | 0.236716 |
| D | East | 2 | 0.372940 |

Rooms B and C meet at **portal 1**. Each room has a different second
portal. Counting the mouths alone would give the same answer for both.
Summing the unrounded volumes gives 0.906648 Å³ to six decimal
places. When a wet region crosses a cut,
each room receives only its share of that region.

| Portal | Rooms | Position along x (Å) | Free area (Å²) | Probe radius at closure (Å) | Limiting atom indices |
| ---: | --- | ---: | ---: | ---: | --- |
| 0 | A and B | −2.5 | 0.02573204 | 1.6015625 | 4–7 |
| 1 | B and C | −0.625 | 0.00639434 | 1.5625 | 8–11 |
| 2 | C and D | 1.875 | 0.00639434 | 1.5625 | 12–15 |

## Two closures at the same radius

At 1.5625 Å the probe touches the atoms of two different rings.
Strict passage closes at both. Room C loses access to both neighbors
at once. A and B still communicate through portal 0. At 1.6015625 Å
that passage closes as well.

| Probe radius (Å) | Components in increasing x, labeled by the room centers they retain | Public topographic features |
| ---: | --- | --- |
| 1.5234375 | ABCD | Channel |
| 1.5625 | AB · C · D | Pocket · Void · Pocket |
| 1.6015625 | A · B · C · D | Pocket · Void · Void · Pocket |

The letters track the original interval midpoints, all of which
remain free here. The volume available to each center changes with
the radius. The independent checker verifies the components and their
exterior openings. TopoMT assigns the public feature names.

## Follow the central passage

Run this example from a source checkout. The BenchLab helper constructs
the exact five-ring input and captures a strict DFND result. The same
query applies to a supported Channel in your own `Topography`.

```{code-block} python
from devtools.benchlab.axial_chain_readback import captured_channel
from topomt import pyunitwizard as puw

topo = captured_channel()
(channel,) = topo.get_features(by='type', value='channel')
profile = topo.get_feature_axial_capacity(channel.feature_id, include_chamber_chain=True)
chain = profile['chamber_chain']
assert chain['status'] == 'resolved', chain['reason']

def rounded(interval, unit, digits):
    lo, hi = [round(float(puw.get_value(x, to_unit=unit)), digits) for x in interval]
    assert lo == hi
    return lo

rooms = chain['rooms']
room_volumes = [rounded(r['volume_interval'], 'angstroms**3', 6) for r in rooms]
central_area = rounded(chain['portals'][1]['area_interval'], 'angstroms**2', 8)
first_joins = profile['cores'][rooms[2]['core_id']]['first_join_throat_indices']
print(room_volumes, central_area, first_joins)
```

Read the last value, `[1, 2]`, in the direction of decreasing probe
radius. Both neighbors first become reachable from C at the same
threshold. The two entries refer to separate physical passages.
Ordering them along the axis keeps this tie intact.

The part IDs belong to the measured partition. The query leaves
the registered features unchanged.

## Which atoms line the two interior chambers?

The narrow ring between B and C belongs to both walls. To see which
atoms contribute, [register the chain](../../../user/reading_topography.md#register-every-room-in-a-chain)
and query each chamber by ID. The example starts from the same
five rings and needs no choice of a cutting plane.

```{code-block} python
from devtools.benchlab.axial_chain_readback import captured_channel
from topomt import pyunitwizard as puw

topo = captured_channel()
(channel,) = topo.get_features(by='type', value='channel')
registered = topo.register_axial_chamber_chain(channel.feature_id)
roles = [topo.get_feature_atom_contacts(room) for room in registered]
common = sorted(set(roles[1]['wall_atom_indices']) & set(roles[2]['wall_atom_indices']))
contacts = [float(puw.get_value(r['contact']['area'], to_unit='angstroms**2')) for r in roles]
print(common, contacts)
```

| Chamber | Wall and contactable atom indices | Wall seen by the center (Å²) | Reachable atomic surface (Å²) |
| --- | --- | ---: | ---: |
| A | 0–7 | 2.429275 | 0.599319 |
| B | 4–11 | 1.753314 | 0.443622 |
| C | 8–15 | 2.871510 | 0.736167 |
| D | 12–19 | 3.788796 | 0.945187 |

The shared atoms are 8–11. Each room touches its own patch on each
of those atoms. Summing the four contributions atom by atom recovers
the parent areas. The three planar sections contribute zero atomic
surface. Wall and contactable lists coincide in this example.

We [specified a second mesh and a pose test](serial_registration_protocol.md)
before measuring the chambers. Twelve buried atoms change the tetrahedra
and some contribute support. All four rooms retain the same physical
wall and contact areas. Some wet regions now contribute to both B and C.
Assigning each entire region to just one room would lose that information.

A test sphere of radius 1/512 nm centered on the axis at portal 1
occupies half its volume in B and half in C. It occupies zero in A and
D on both meshes. This measures overlap with the empty space in the
resident tetrahedra using the original atomic radii. It has a separate
denominator from the probe-center volumes at the top of this page.

## Reproduce the measurements

The checker retained all 20 atoms in each slab. For each section
we integrated the remaining area between the four limiting corner
disks. The independent and DFND intervals overlap for every volume
and area. Python and Rust clipping on the SciPy/Qhull mesh agreed
on wet and dry graph records, component and opening assignments,
and the ordered measurements. Reversing the input while retaining
source atom IDs preserved the physical assignments.

The second command needs the optional TopoMT Rust companion. Use
new paths for both outputs. The tests can also run with Python alone.

```sh
python -m devtools.benchlab.axial_chain_reference reference.json.gz
python -m devtools.benchlab.axial_chain_readback results.json.gz
python -m pytest --receptor=llm devtools/tests/test_axial_chain_reference.py tests/test_axial_chamber_chain.py
python -m devtools.benchlab.serial_chamber_reference walls.json.gz
python -m pytest --receptor=llm devtools/tests/test_serial_chamber_reference.py tests/test_serial_chambers.py tests/test_serial_chamber_geometry.py
```

{download}`Independent reference <axial_chain_reference_v1.json.gz>` ·
{download}`DFND and Topography observations <axial_chain_dfnd_v1.json.gz>` ·
{download}`Independent chamber walls <serial_chamber_reference_v1.json.gz>` ·
[Earlier rectangular tubes](rectangular_throats.md)

```{toctree}
:hidden:

axial_chain_protocol
serial_registration_protocol
```
