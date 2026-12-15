# Direct escape and physical openings on the paired lattices

**14 December 2026.** [Decision under #180](../pending_proposals/dfnd_channel_wall_evidence.md#paired-lattice-decision)
· [BenchLab results](../../docs/content/benchlab/synthetic/pathological_jittered_cube/lattice_exposure.md)
· [protocol](../../docs/content/benchlab/synthetic/pathological_jittered_cube/lattice_protocol.md)
· [tests](../../tests/test_lattice_exposure.py).

## Scope and identity

Commit `7b88527` fixed the geometric checks before integration. Commit
`b080f5d` records the [implementation](../../devtools/benchlab/lattice_exposure.py)
and four compressed archives. Commit `383f816` adds the reader and
the window comparison. Each source binds the exact center hull, probe,
reference positions, parent, opening IDs, patches and nullable mouth
IDs. The cases are the 61-site catalog PDBs. The independent receipt
binds the original PDB digest and the received binary64 model. The
existing transect protocol pins the receipt files. Read the full
receipt for 1.4 Å since the earlier transect only covered 0.4 Å.

Run the public query with `shared_faces`, `min_size=0` and one worker.
Check the complete reference incidence. Locate each exact reference
point in the strict DFN. Require one distinct opening per point with
that parent. Match across cases by nominal grid side and square. The
three positive axial rays and a diagonal ray from $(-1,-1,-1)$ Å
reach the same remaining opening. Multiple null mouth IDs must never
collapse the 49 entries on `PRC-1`. The public profile preserves all
of them. No query defaults or scientific registration rules changed.

The earlier [shared record](../shared_development_data.md) under
`benchlab/thin-tubes-and-cubic-lattices-2026-12-05/` defines a nominal
center on the **received hull** by holding the two in-plane coordinates
fixed and taking the negative end of that coordinate line. Starting
from −6 Å on that line is inside both hulls at all tested squares.
The displaced −x (4, 1) center is covered, yet its free opening has
area 0.021292 Å². Evaluating at the old plane of −8 Å would test a
different point. The replay uses portable versioned inputs only.

## Geometry and controls

**Area.** The nominal hull has coordinates between −8 and 6 Å with
$x+y+z\leq4$ Å. Relative to the reference point its seven inequalities
have a common right hand side of 7 Å. The largest left hand side gives
the first face reached radially. Clip each power-cell triangle by
the six comparisons with the other directions and integrate the part
outside the controlling expanded sphere. The tie planes pass through
a strict interior point, so no hull triangle has positive area on a
tie. Keep true sloped area. Compare the sum for each opening with the
uncut patch sum and the grand total with the three-dimensional power
integration. The two area routes share the disk integration primitive.

For an independent check on each regular grid rectangle with sides
$a,b$ and expanded radius $R$, neighboring disks overlap and opposite
disks are disjoint. No other atom reaches the window. Subtract four
quarter disks and restore one lens for each pair of opposite edges.

$$
A=ab-\pi R^2+L(a)+L(b),\qquad
L(s)=2R^2\arctan\left(\frac{\sqrt{4R^2-s^2}}s\right)
-\frac{s}{2}\sqrt{4R^2-s^2}.
$$

All 48 bounds overlap the respective patch sums using the actual
binary64 spacings. The angular and square root arithmetic is shared.
[Curved walls and moments](opening_shape.md) use the same fixed-model
bounds as the preceding three controls. Distinct atoms contributing
positive wall area number 61 at 0.4 Å and 48 at 1.4 Å in both cases.
The two largest principal spreads coincide within reported precision
for the regular lattice. No unique long axis follows from such a tie.

**Direct escape.** Let $D$ be the interior of the center hull clipped
to $x,y,z\geq-4$ Å. For each atom $i$ with center $c_i$, check
$\min_k c_{ik}+R_i<-4$ Å with $R_i$ including the probe. The same
separating coordinate remains valid for every position in $D$ and
every subsequent displacement with nonnegative coordinates. Exact
halfspace intersection gives the volume. For the regular hull this
also equals the volume of a simplex clipped by three disjoint corner
cuts, $(16^3-3\cdot6^3)/6$ Å³ at nominal coordinates.

Every first crossing belongs to the shared opening. The set of starts
is convex and the nonnegative unit directions are connected. Radial
exit from the interior of a bounded convex polytope is continuous in
both arguments. Its image therefore lies in a single free opening,
identified by the checked rays. This argument covers all directions
in that octant, irrespective of sampling. The volume is a lower bound
on the support with this property. The argument permits other
passages and supplies no probability of using a particular opening.

## Reproduction

Set `T` to a disposable task directory and use a fresh output path.
Substitute `pathological_perfect_cube` or
`pathological_jittered_cube` and either 0.4 or 1.4 in angstroms.

```bash
python -m devtools.benchlab.lattice_exposure pathological_perfect_cube 0.4 "$T/new.json.gz"
python -m pytest tests/test_lattice_exposure.py
```

Replays pin the original archive digests, independently receive every
opening on each available strict backend, compare the source records,
check the integral sums and recompute shape and centroid status from
the stored moments. Full integrations used Python. A fresh run has
its own attribution. Compare interval overlap and identity separately
from the execution record.

| Lattice | Probe (Å) | Elapsed (s) | User CPU (s) | Peak RSS (KiB) |
| --- | ---: | ---: | ---: | ---: |
| Regular | 0.4 | 24.23 | 23.53 | 284960 |
| Displaced | 0.4 | 193.87 | 191.89 | 299488 |
| Regular | 1.4 | 15.48 | 14.92 | 283132 |
| Displaced | 1.4 | 95.35 | 94.44 | 296312 |

Measurements used `MolI_dev@3.14` on Ixtlilton, one idle-priority CPU,
one thread per library, 300 CPU seconds per query and a 2 GiB address
space limit. Times include startup and all checks. They describe the
integration study, with no inference about routine DFND speed.

The 29 tests of the lattice, openings and walls passed in 30.00 s.
Another 103 tests of the three earlier controls, public profiles,
local exits, BenchLab reader, documentation, attribution and report
checks passed in 110.30 s. The strict queries exercised both Python
and the Rust extension built offline in scratch. Ruff, bounded mypy,
both indexes and strict single-worker HTML passed. The notebook and
four data downloads reproduced the saved tables and PNG byte for byte.
The [normal checkpoint route](../forgejo_receiving_2026_11_20.md)
retains full-suite, distribution and platform qualification.
