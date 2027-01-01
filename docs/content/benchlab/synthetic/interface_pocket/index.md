# A buried cavity shared by two participants

Carve a sphere of radius 6 Å at the nominal contact plane between
two blocks. The frozen structure has 200 argon sites on each side.
At a probe radius of 1.4 Å the origin and (0, 0, 3.2) Å are free,
and (0, 0, 5.6) Å is blocked. The full reference partition recovers
one enclosed region. DFND registers `VOI-1` with zero `Mouth`
objects.

The dry graph has one bank with 2,390 tetrahedra, including 286
with sites from both blocks. Inside the void the probe can reach
physical wall patches on 24 atoms from each participant.
The two participants retain their identity in an explicitly
declared association.

The carrier vertices contribute 14 left and 18 right atoms.
The public contact report recovers all 48 physical wall atoms.
Download the {download}`source atom roles <contacts_v1.json>`.

The [open variant](../interface_pocket_open/index.md) removes sites
along the upper approach and gives the enclosed region a way out.

## Reproduce this case

Download the {download}`frozen PDB <../../../../../topomt/data/synthetic/interface_pocket.pdb>`
and the {download}`reference and observations <reference_v1.json>`.
The [comparison and example](../relief_and_interface_comparison.md)
explain the point query, dry bank and participant evidence.
