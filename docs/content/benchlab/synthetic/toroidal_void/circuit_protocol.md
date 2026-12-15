# A circuit without mouths

The [existing study](index.md) establishes a winding loop in REG-22 at
0.53 Å and a covered half-plane at 1.4 Å. These outcomes are known.
Can we find a loop from the atoms alone given the axis, identify its
owner on the strict DFN and bound the largest probe for this motion?

- PDB SHA-256 `eb02f33f53398ff841ae07b2c852e26c78c3752bcc06cac243d83043d73df888`
- Reference SHA-256 `d43f479f9a4401a0009d2bfde47113d02b62f48627ac12aa27e65442b4efd47e`

## Freeze before searching

Use the 240 equal-radius spheres (1.88 Å) and the complete closed
center hull in the received binary64 nm model. Require strict clearance.
Use the z axis through x = y = 0 and the positive x ray in projection.
Give the search neither reference stations, region assignments nor
terminal points. Check the old polygon only after selecting a cycle.

1. Verify coverage of the axial segment at 0.53 Å and the half-plane
   y = 0, x ≥ 0 inside the hull at 1.4 Å with independent subdivisions.
   Require a covering atom for a whole piece or proof of hull exclusion.
   Leave unfinished coverage unresolved.
2. Reconstruct the complete clipped nearest-site graph as for the
   [helix](../helical_tube/routes.md). Test every segment against all
   atoms. Count signed, half-open ray crossings exactly. Reject a free
   segment touching the axis. At each probe, count the graph components
   including isolated vertices, ordinary independent graph cycles and
   components supporting nonzero winding. Expect 89 and 12 components
   respectively, all enclosed. Require agreement with the strict DFN,
   public voids and reference. Pause on a physical discrepancy.
3. Seek a widest cycle of nonzero winding by varying an exact squared
   clearance threshold. A consistent integer label difference on every
   surviving edge must rule out winding at the limiting size. Require
   a physical witness with the same minimum and a justification for
   passing from continuous paths to graph winding before claiming a
   sharp bound. Otherwise preserve the gap. Record winding and reversal,
   length, clearance and limiting atoms. A closed path has no meaningful
   end-to-end tortuosity. Check any shortcut anew.
4. At 0.53 Å identify the owning void by matching the independently
   supplied representative, and follow the entire selected path in
   both directions on the strict DFN. Check the 1.4 Å obstruction.
   A cycle does not give the void an opening. Do not infer the absence
   of all loops from a negative test for this axis.

Use one idle-priority CPU with one native thread, 2 GiB address space
and 300 CPU seconds per stage. Bound the axis and plane checks to
65,536 subdivision nodes each. Reuse the existing clipped-cell limits.
Preserve incomplete evidence on budget exhaustion.
