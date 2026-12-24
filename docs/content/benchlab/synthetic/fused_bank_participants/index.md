# Two molecular participants in one dry bank

The input uses two synthetic chains A and B around a five-site cavity.
A sixth atom on chain X is excluded before triangulation. MolSysMT
resolves the chain selections on the captured frame, and the input
context maps them back to the original PDB rows. The retained
zero-based source indices are 0, 1, 3, 4 and 5.

## Compare the bank and wall evidence

At a probe radius of 2.2 Å, strict DFND reports one `Pocket` with
one `Mouth`, and one dry bank supported by atoms 0, 1, 3 and 5.
Both chains occur in the bank. The native bank-based interface
flag is false. A separate all-atom contact calculation confirms
the wall contributors to the captured pocket.

The box $|x|,|y|\leq 1/16$ nm and $7/32\leq z\leq9/32$ nm
selects a part of that pocket. Independently enumerate the free
piece of the box and verify the positive-area patches for individual
atoms. The selected atoms below meet the physical wall criterion
at the stated support.

| Participant | Whole-pocket wall atoms | Wall atoms in the box |
| --- | --- | --- |
| Chain A | 0, 1 | 0, 1 |
| Chain B | 3, 4, 5 | 3, 5 |
| Chain B restricted to residue 2 | 4 | None |

The last row tests a selection with whole-pocket evidence and no
wall contribution inside the box. For this cut, the trial reports
insufficient local wall evidence for the restricted participant.

## Bind the evidence to the original pocket

Read the participant selections from the retained MolSysMT snapshot.
Use the spatial reference of the captured pocket when recovering
the contact records. Saving and restoring the result, renaming the
pocket and mouth, and repeating the calculation in picometres
preserve the original source roles. The same evidence is rejected
for an opening used as the wet endpoint, another source occurrence
with an identical result key, and a second probe on the same input.

The trial establishes localized wall contributions for explicit
participants. An inferred interface association or a registered
`Interface` requires its own criterion, spatial support and typed
relations.

The [contact-only follow-up](../contact_only_interface/index.md)
compares these wall roles with one distance criterion on the same
participating atoms and on a fully dry control.

## Reproduce the study

Use the {download}`synthetic PDB <input.pdb>` and run from the
repository root with SciPy/Qhull and one strict Python worker.

```bash
python -m devtools.benchlab.fused_bank_participants /tmp/fused_bank.json.gz
```

Download the {download}`participant evidence receipt <observations_v1.json.gz>`.
