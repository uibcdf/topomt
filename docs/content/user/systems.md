# Bundled systems

Use `topomt.systems` to get the coordinate file for a named example. Each
entry is a local path in the installed package. The same file is available
to notebooks, tests and engines that accept its format.

```python
import topomt as tpm

pdb = tpm.systems['regular_tetrahedron']
topography = tpm.get_topography(pdb, method='dfnd', probe_radius='1.4 angstroms')
print(tpm.systems.info['regular_tetrahedron'])
```

The [regular tetrahedron](../benchlab/synthetic/regular_tetrahedron/index.md)
is the original four-carbon PDB used in the BenchLab comparisons.
