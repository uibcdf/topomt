# Toroidal cavity control

Can a spherical probe complete a circuit around the core of a sampled
toroidal cavity? The catalog input carves a nominal torus from a 240-atom
argon block. All atoms have radius 1.88 Å. The same center hull is used
at both probes.
{download}`Frozen PDB <../../../../../topomt/data/synthetic/pathological_toroidal_void.pdb>`.

| Probe (Å) | Free regions | Hull openings | Independent check around the axis |
| ---: | ---: | ---: | --- |
| 0.53 | 89 | 0 | A closed loop winds once around the axis in one region |
| 1.4 | 12 | 0 | A covered half-plane blocks winding around the same axis |

At 0.53 Å, all 48 segments of a polygon at $z=0.8$ Å are strictly free.
The polygon lies in the verified center hull. The entire axial segment in
that hull is covered by expanded atom balls. The certificate checks the
ends of 128 axial intervals in their covering balls and uses convexity to
cover each whole interval. A contraction of the polygon would have to
cross the blocked axis because the polygon winds around it once.

At 1.4 Å the verifier intersects the checked cells with the half-plane
$y=0$, $x\geq0$. Each resulting polygon is covered by its owning expanded
ball. Any path that winds around the axis must meet that half-plane. The
complete topology certificate separately checks the 12 enclosed regions
at this probe. The loop and half-plane checks concern winding around this
particular axis.

The [system notebook](system.ipynb) shows the loop and the covered cut.
The [DFND notebook](dfnd.ipynb) follows the checked free regions into
public `Void` features at both probes. Python and Rust recover the same
partitions and agree with the validator. The winding evidence in those
notebooks comes from the independent geometric reference.
{download}`Reference summary <reference_v1.json>`.

The [circuit study](circuit.md) searches for winding directly on the
DFN and checks which passage closes as the probe grows. Follow the
two routes in the [clearance notebook](inspect_circuit.ipynb).

```{toctree}
:hidden:

system
dfnd
circuit
```
