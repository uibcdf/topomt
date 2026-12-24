# Molecular contact evidence without a cavity

The input contains two synthetic chains at the corners of two facing
squares. Their spacing takes three values in three frames. A decoy
chain X is excluded. MolSysMT resolves the two chains on the retained
frame and maps their atoms back to the original source rows.

## Check the contact criterion separately from probe fit

Use a stated experimental criterion, a Cartesian center distance
of at most 3.75 Å. Compare every cross-chain distance from MolSysMT
with exact squared distances from the received coordinates. Accept
equality by comparing those squared distances. A lateral mismatch
costs at least 5 Å, so only the four face-to-face pairs can qualify.

| Separation | Pairs within criterion | DFND wet features | DFND dry banks |
| ---: | ---: | ---: | ---: |
| 2.50 Å | 4 | 0 | 1 |
| 3.75 Å | 4 | 0 | 1 |
| 5.00 Å | 0 | 0 | 1 |

At a DFND probe radius of 3.75 Å the center hull is fully excluded.
In each nearest-corner octant, the box midpoint bounds the maximum
distance from its corner. The expanded corner sphere exceeds that
distance at all three separations. The native graph has no wet
components or openings, and its structural inventory is dry.

The receipt localizes the molecular evidence by source atom pairs
and their midpoints. Those midpoints describe the pair geometry.
Area, a cavity volume and a localized interface surface require
their own support and measurement.

## Apply the same criterion to a wet control

In the [fused-bank pocket](../fused_bank_participants/index.md) the
same threshold admits two pairs. Both involve the lower atom of
chain B. The independently checked local wall has two B contributors,
so a contact pair and a local wall role describe separate observations.
Selecting only the upper atom of chain B gives an empty set of
qualifying pairs and insufficient local wall evidence. The two
selections still exist on the captured source.

## Bind contact evidence to the captured frame

Trusted local restoration and a change to picometres preserve the
pair evidence. Another frame and an independent capture with the
same result key each reject that evidence. The trial requires two
disjoint nonempty participant selections. Reprobing the **same**
input occurrence leaves its molecular pairs intact. Wall evidence
continues to follow its particular wet query.

These controls establish the outcome of one named distance criterion.
The typed interface registry and a separately localized mixed
`Interface` retain their own acceptance checks.

The [planar patch follow-up](../planar_interface_patch/index.md)
compares pair locations with an independent area criterion and
retains a declaration when the measured criteria fail.

## Reproduce the study

Use the {download}`three-frame synthetic PDB <input.pdb>` and run
from the repository root with SciPy/Qhull and one strict Python worker.

```bash
python -m devtools.benchlab.contact_only_interface /tmp/contact_only.json.gz
```

Download the {download}`contact-only evidence receipt <observations_v1.json.gz>`.
