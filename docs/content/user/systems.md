# Bundled systems

Use `topomt.systems` to find the files for a named example. The first key
selects the system, and the second selects a file by name. Each file entry
is a local path in the installed package and can be passed to notebooks,
tests and engines that accept its format.

```python
import topomt as tpm

pdb = tpm.systems['regular_tetrahedron']['regular_tetrahedron.pdb']
topography = tpm.get_topography(pdb, method='dfnd', probe_radius='1.4 angstroms')
print(tpm.systems.info['regular_tetrahedron'])
```

The [regular tetrahedron](../benchlab/synthetic/regular_tetrahedron/index.md)
is the original four-carbon PDB used in the BenchLab comparisons.
For the six-carbon passage experiment, use
`tpm.systems['separated_gates']['separated_gates.pdb']`.
The [separated gates study](../benchlab/synthetic/separated_gates/index.md)
uses this file for the molecular view, reference, DFND and local comparators.
The [parallel passages study](../benchlab/synthetic/parallel_passages/index.md)
repeats that unit three times along the 1–2 edge. Its 16-carbon coordinates are
available as `tpm.systems['parallel_passages']['parallel_passages.pdb']`.
The [twin hexagonal pores](../benchlab/synthetic/twin_hexagonal_pores/index.md)
enclose those same 16 carbons in two adjacent tubes. Use
`tpm.systems['twin_hexagonal_pores']['twin_hexagonal_pores.pdb']` for the complete assembly.
