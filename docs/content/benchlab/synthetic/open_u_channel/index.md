# Open U-shaped channel

Can DFND keep two mouths distinct when they lie on the same hull plane?
This control carves a U into a regular 3 Å argon lattice. The remaining
104 atoms have radius 1.88 Å. The probe radius is 1.4 Å.
{download}`Frozen PDB <input.pdb>`.

The original lattice spans $-9\leq x\leq 9$, $-4.5\leq y\leq 4.5$ and
$0\leq z\leq 12$ Å, with a 3 Å step along each axis. The bridge removes
sites at $z=3,6$ Å with $|x|\leq 6$ Å. The arms remove sites at
$z\geq 6$ Å with $|x|=3$ or $6$ Å. Both cuts affect only the inner rows
at $y=\pm1.5$ Å. The remaining sites have their exact lattice coordinates.

The arms rise along $z$ from a bridge at 4.5 Å to two openings on the upper
face at 12 Å. Their axes are at $x=\pm 4.5$ Å and $y=0$. The independent
checker verifies the two vertical segments and the connecting horizontal
segment against every atom. The full center-hull partition certifies one
free region with two distinct openings, both on the plane of the upper
face. The intact row at $x=0$ blocks passage across the middle of that face
at this probe radius.

The [system notebook](system.ipynb) shows the cross-section and the three
checked segments. The [DFND notebook](dfnd.ipynb) verifies one `Channel`
with two `Mouth` children and follows four native hull-face witnesses into
the two openings. The two apertures share a supporting plane and have
different source-face patches.
{download}`Reference summary <reference_v1.json>`.

See the [catalog U-shaped cut](../u_channel/index.md) for the case that
motivated this control.

```{toctree}
:hidden:

system
dfnd
```
