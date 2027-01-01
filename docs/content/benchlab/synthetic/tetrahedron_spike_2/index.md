# An off-center tetrahedral spike

Narrow the base in x and move the tip to (0.2, 0, 10) Å. The
base area is 4.8 Å² and the center hull volume is **16 Å³**.
The tip projection has barycentric weights 3/4, 1/8 and 1/8 in the
order of the base atoms. It remains strictly inside the base.

The probe fits at (−2/15, 0, 5) Å at 1.4 Å. In the binary64 model
use the exact position in the receipt. The three lateral hull
patches form one opening and DFND registers a `Pocket` with one
`Mouth`. The largest probe radius is between 3.375746 and
3.375747 Å. At 4.0 Å the tetrahedron is dry.

The geometry of the [centered spike](../tetrahedron_spike/index.md)
and this spike gives different hull volumes and limiting probe
sizes. Removing the tip leaves a reference of rank two in both
systems. The captured dry relief assessment requires a volume on
both sides of that comparison.

## Reproduce this case

Download the {download}`frozen PDB <../../../../../topomt/data/synthetic/tetrahedron_spike_2.pdb>`
and the {download}`reference and observations <reference_v1.json>`.
The [comparison and example](../relief_and_interface_comparison.md)
explain the point query, dry bank and participant evidence.
