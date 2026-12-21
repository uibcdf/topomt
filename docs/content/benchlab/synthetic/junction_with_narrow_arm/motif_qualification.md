# Public motif queries on reserved controls

The [qualification protocol](motif_qualification_protocol.md)
checks the two new queries against frozen synthetic references.
Both strict clipping backends produced matching observations,
including wet passages and the dry graph on the same SciPy/Qhull
mesh. The optional queries preserve the original detection records.

| Control | Verified public behavior |
| --- | --- |
| Narrowed arm | One degree-three junction hypothesis and the three independently identified mouths. The narrowing remains in the west arm. |
| Rejoining side arm | The direct and returning polylines both pass the clearance query and reach the same two mouths. A three- or four-opening junction query is unavailable. |
| Narrow four-ring tube around closure | The same centerline fits at the lower probe. At the upper probe it is blocked and the two rooms have separate finite owners. |

Along the bend, surviving cross-sections and all-atom clearances
measure different aspects of the same route. On the lattices,
matching terminal incidence still leaves spatial assignment error.
The positive controls and the documented unavailable results
qualify these specific queries on the stated inputs.

{download}`Deterministic qualification results <motif_qualification_v1.json.gz>` ·
[How to read the results](../../../user/reading_topography.md#measure-clearance-along-a-route).

Replay from a source checkout using one worker and a fresh output
path. Detection, registration and optional query times are printed
separately from the deterministic archive.

```bash
python -m devtools.benchlab.motif_qualification qualification.json.gz --backend python
```

```{toctree}
:hidden:

motif_qualification_protocol
```
