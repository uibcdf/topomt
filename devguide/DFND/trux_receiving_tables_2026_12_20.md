# Checked T-Rux table intake in DFND

20 December 2026 · [TopoMT #198](https://git.uibcdf.org/MolI/topomt/issues/198) ·
[Receiving contract](trux_receiving_contract.md)

The same T-Rux mesh can supply oriented tetrahedra, face and edge
incidence and reciprocal slots. DFND can consume that topology while
owning the gate, intrusion, residence, solvent and graph calculations.
This isolated trial tests the TopoMT receiver on source
`54deba838227e34c972b3865a69e6c953c5cf95b`. The live constructor has
its existing default route.

## Checked handoff

The reference requests T-Rux tetrahedra and neighbors, then lets TopoMT
rebuild the tables. The handoff requests T-Rux's topology profile and
calls the existing receiving validator. The validator checks bounds,
positive orientation, both reciprocal slots, the actual vertex keys
and first-appearance IDs. The handoff checks the same oriented cells
and neighbor rows again at the consumer seam. It retains lexicographic
unique-face order for gate and intrusion calculation, uses the
provider's first-appearance face and edge IDs and gathers the opposite
face slot directly. Numeric arrays enter the same immutable DFND
snapshot. The labels from T-Rux #3 are an independent option.

## Evidence

| System | Rebuild to a usable substrate | Checked handoff | Handoff validation |
| --- | ---: | ---: | ---: |
| Separated gates | 22.4 ms | 22.6 ms | 0.7 ms |
| 3PTB | 1,586.5 ms | 1,471.2 ms | 62.6 ms |
| 5CNA | 7,396.8 ms | 6,383.3 ms | 336.9 ms |

Medians are from three isolated, alternating pairs per system on
one CPU. The complete preparation clock covers mesh output, the
receiving check and the receiver. Full queries run once per arm and
probe after the first preparation. All scientific and ordered topology
fingerprints, complete raw DFND checksums and public feature inventories
matched. The separated-gates control also passed with source IDs 19, 26,
33, 40, 47 and 54 and preserved connection at 1.0 Å and separation at
1.4 and 1.6 Å. Corrupt reciprocal slots, face IDs and edge vertices were
rejected by the receiving check.

On 5CNA the median cost for the face table fell from 292.4 to 26.2 ms;
the edge table from 428.9 to 0.7 ms; reciprocal-slot lookup from 336.4
to 1.1 ms. The two strict queries took 47.62 and 47.19 seconds. These
single query observations describe the remaining cost after preparation.
The 5CNA process peaked at 1,226,116 KiB RSS across both arms, including
verification; this does not rank their independent memory needs.

The [measurements and digests](../evidence/trux_receiving_tables_2026_12_20.json)
identify both loaded native binaries. T-Rux's hash is
`02c008f3a533f92a7ce7da21633b28b7aea1d70f9278de97802b12227cf4db36`,
and the TopoMT clipping companion's hash is
`98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2`.
The preparation still uses a one-worker T-Rux constructor.

## Reproduction

Use MolI_dev@3.14 and isolated builds of T-Rux with the previously verified
topology outputs and the TopoMT clipping companion. Keep both on a
process-local Python path. In a scratch source copy of TopoMT at the
indicated commit, apply
`devtools/benchlab/trux_table_trial/receiver.patch` and copy its sibling
`run.py` to `devtools/benchlab/trux_receiving_tables.py` in that copy.
The patch is for BenchLab; it injects independently checked tables
through the private source receiver.

From the scratch checkout, prepend those two isolated builds and the
checkout itself to `PYTHONPATH`. Pin one available physical CPU, set
BLAS/OMP thread limits to one and use the prepared PDB paths validated
by the original receiver. For each case run:

```bash
python -m devtools.benchlab.trux_receiving_tables separated_gates
python -m devtools.benchlab.trux_receiving_tables 3ptb
python -m devtools.benchlab.trux_receiving_tables 5cna
```

Qualify the configurable receiver against a published T-Rux revision and
the shared editable before adopting it. A later performance check can
profile the remaining residence, solvent and clipping work.
