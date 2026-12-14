# How can a tube close without losing a neighbour?

At 2.15 Å the probe can cross the tube. At 2.17830115557 Å the
two ends of the narrow-gap tube reach different rooms. Yet every pair
of neighbouring wet tetrahedra still has a crossing. **The passage
breaks inside a tetrahedron.** Two of its faces lead to one room and
the other two lead to the other room.

[Inspect the split and rebuild the paths](inspect_buried_split.ipynb).
For a local run, save the {download}`notebook <inspect_buried_split.ipynb>`
and {download}`DFN observations and checks <buried_split_results_v1.json.gz>`
together. The drawing uses Matplotlib.

## Change the mesh while keeping the tube

Start with the four rings of the [competing closure study](closure_refinement.md).
Add four smaller balls, one inside each ball of the throat ring.
Their centers remain inside the old hull. In nm, the squared distance
to each host center is $24/1024$. The squared difference in radii
is $25/1024$. Adding the probe radius to both radii preserves this
inequality. The new balls can never exclude a previously free position.

The extra centers do change the ordinary Delaunay triangulation.
Their empty circumsphere forces a tetrahedron across the throat.
Two points inside it, on the tube axis at $x=-0.3125$ and
$-0.1875$ nm, stay free around closure. Once the throat plane at
$x=-0.25$ nm is covered, the points lie on opposite sides of a barrier.
The [protocol and input](buried_split_protocol.md) give the test
conditions. The {download}`independent checks <buried_split_reference_v1.json.gz>`
cover the whole hull and that tetrahedron.

## Follow the two entrances

The earlier search required one wet region per occupied tetrahedron.
On all four new meshes it stops at the trial radius 2.284375 Å as
soon as the central tetrahedron contains two. The strict DFN itself
provides both regions.

Instead, remember the hull triangles of each initial opening. Follow
a surviving opening only if its triangles belong to one original
entrance and that entrance has a single successor. Keep wet regions
distinct everywhere inside the tube. The search uses these groups
and openings alone. It has no information about the throat position,
the two axial points or the expected closure radius.

| Control | Graph queries | What the probe could reach at the upper bound | Assign sides? |
| --- | ---: | --- | --- |
| Throat closes first, wide gap | 20 | One room per entrance | Yes |
| Throat closes first, narrow gap | 24 | One room per entrance | Yes |
| Left entrance closes first | 23 | Both rooms through the right entrance | No |
| Simultaneous by construction | 28 | One sealed room and one open room | No, order unresolved |

Across the **95 paired queries**, the original and modified meshes
agree on every radius and the number of entrances to each connected
region. The last row illustrates why a search can exhaust its budget
without establishing whether two events coincide.

## Where did the crossing go?

For both selected probes, the 16-site tube separates across two links.
On the 20-site mesh the initial graph has 22 wet nodes. Removing
node 7 alone leaves groups of 8 and 13 nodes. Restoring it reconnects
the entrances.

Increasing the radius produces a different change. Node 7 has **two
descendants** in the same tetrahedron, one connected to the left and
the other to the right. This gives groups of 9 and 14. If we merge
the descendants back into their parent, we recover all 26 original
links with their crossing counts and incorrectly reconnect the rooms.
The node numbers belong to these particular graphs.

The independent all-atom validator checked 265 wet witnesses and
44 hull patch witnesses across the starting radius and both bracket
endpoints of each control. For each selected split, it checked all
42 tetrahedra with positive volume at both radii. Two flat rows
carry no wet region. All 46 child-to-parent assignments agree with
local containment and with transfer via the last connected probe.

The physically reproducible observation here is **which room each
entrance reaches**. Neither the number of graph edges at the cut nor
the number of nodes measures its physical size. These artificial
nested balls test the strict Python DFN on one tube family. Chamber
boundaries in `Topography` remain an open question.

The [volume experiment](throat_volumes.md) follows the same parent
and both children to measure how much space each room gains or loses
when a whole node is assigned to one side.

Reproduce the two records from the checkout with one worker.

```sh
python -m devtools.benchlab.buried_split_reference reference.json.gz
python -m devtools.benchlab.buried_split results.json.gz
```

```{toctree}
:hidden:

buried_split_protocol
inspect_buried_split
throat_volumes
```
