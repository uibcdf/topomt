# Parallel passages

Can two separate passages both cross six of the same tetrahedra? Three copies
of the [six-carbon unit](../separated_gates/index.md)
are spaced 4 Å apart along the edge joining atoms 1 and 2. Adjacent copies share
one carbon. The resulting 16-carbon system has finite ends. The two colored
paths in the [system notebook](system.ipynb) visit the interiors of both B and D
in every copy.

| Probe radius | Free regions in each B and D | Free regions in the whole hull | Left to right within the hull | DFND wet groups | Physical hull patches, validator and DFND |
| --- | --- | --- | --- | --- | --- |
| 1.0 Å | 1 | 1 | Connected | 1 | 5 |
| 1.4 Å | 2 | 2 | Disconnected | 1 | 2 |

Both paths run from one end of the system to the other at both radii. At 1.4 Å
each free region meets the exterior in one connected boundary patch. The
[DFND notebook](dfnd.ipynb) identifies the four new finite neighbors across
the central faces and checks the graph walk from A through B to C.

The frozen notebooks and native observations on this page use the local-capacity
query. The shared-face query recovers one finite region at 1.0 Å and two
at 1.4 Å. Each of the latter owns one connected hull opening. Its local region
IDs survive promotion to public features.
{ref}`Inspect the strict query <shared-face-dfn>`


```{toctree}
:hidden:

system
dfnd
```

Use the {download}`16-carbon PDB <../../../../../topomt/data/systems/synthetic/parallel_passages.pdb>`
for both experiments.

```python
import topomt as tpm

pdb = tpm.systems['parallel_passages']['parallel_passages.pdb']
```
