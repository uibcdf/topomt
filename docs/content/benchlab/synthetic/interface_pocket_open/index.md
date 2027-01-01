# An open cavity shared by two participants

Add an axial cut towards +z to the
[buried case](../interface_pocket/index.md). The open variant has
198 argon centers on each side. Both structures use jitter in the
builder, so compare their separate frozen PDBs.

At a 1.4 Å probe the origin and the two upper landmarks at
z = 3.2 and 5.6 Å belong to one connected region. Two free
hull face patches form one opening. The recovered `POC-1` has
one `Mouth` and its physical wall includes 26 atoms from each side.
The public contact report matches all 52 wall atoms. The carriers
use 24 atoms on the left and 20 on the right.
Download the {download}`source atom roles <contacts_v1.json>`.

The dry graph remains one bank with 2,351 tetrahedra, including
235 with sites from both blocks. Declaring the participants
records their original source indices. The association and the
wet family describe the same input at different levels.

## Reproduce this case

Download the {download}`frozen PDB <../../../../../topomt/data/synthetic/interface_pocket_open.pdb>`
and the {download}`reference and observations <reference_v1.json>`.
The [comparison and example](../relief_and_interface_comparison.md)
explain the point query, dry bank and participant evidence.
