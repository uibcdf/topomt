# Separated gates

A spherical probe can cross from tetrahedron A into B and from B into C.
Can it travel all the way from A to C? Six carbon atoms make this question
solvable by hand. At 1.0 Å the probe can take a detour inside B. At 1.4 Å
both gates are still open, but a covered plane separates them across the
entire convex hull of the atomic centers.

```{figure} artifacts/separated_gates_v1/gate_section.png
:alt: Section through the middle tetrahedron showing a clear upper detour at 1.0 angstrom and a covered central barrier at 1.4 angstrom.

The triangle is the section of B at $y=0$. The blue points belong to
the two different triangular faces AB and BC. The dotted line collides at
both radii. The [system notebook](system.ipynb) proves that the barrier in
the lower panel extends across all values of $y$ in the hull.
```

| Probe radius | DFND resident cells / wet groups | DFND physical hull patches | Reference free regions in B / in hull | AB to BC within B |
| --- | --- | --- | --- | --- |
| 1.0 Å | 4 / 1 | 1 | 1 / 1 | Connected via a detour |
| 1.4 Å | 4 / 1 | 2 | 2 / 2 | Disconnected |

The common model uses carbon radius 1.70 Å, all six atoms as obstacles and
strict clearance. The gate-to-gate passage closes at
$p_* = \sqrt{8}-1.70 \simeq 1.128427$ Å. DFND reports a public
`Percolating` feature at both probes. Its separate physical boundary
calculation resolves the change from one to two free patches.

The frozen notebooks and native observations on this page use the local-capacity
query. The shared-face query recovers one finite region at 1.0 Å and two
at 1.4 Å. Each of the latter owns one connected hull opening. Its local region
IDs survive promotion to public features.
{ref}`Inspect the strict query <shared-face-dfn>`

Place the probe center at $(-4,0,1)$ Å or $(4,0,1)$ Å, on the AB and BC
gates respectively. Each point lies on one free patch shared by two
tetrahedra. At 1.0 Å both points reach the same hull opening. At 1.4 Å
each reaches its own opening. Moving the points into B, to $z=1.5$ Å with
the same $x$ and $y$, gives the same component assignments. Both the Python
and Rust queries reproduce the independent gate-to-gate result.

[Where did the two routes break?](region_transfer.md) follows each
wet region from 1.0 to 1.4 Å. The four neighboring pairs keep their
crossings while both routes through the middle close.
The [signed moment study](local_moments.md) measures where the free
volume lies on each side of B before and after closure.


## Where the two probes can reach

At 1.4 Å, place the centers at $(\pm1.35,0,1.98)$ Å inside B.
Each clears every atom. The midpoint lies strictly inside both balls,
so their sweeps share a positive volume even though the centers stay
on opposite sides. The [worked comparison](../../../user/reading_topography.md#can-two-disconnected-pockets-reach-the-same-place)
bounds the overlap inside the entire hull. B and its reflection D
both contribute. There are no dry cells here.

As a separate control, increase the radius to 1.6 Å. The nearest
central atom is at squared distance at most $x^2+8$ in Å², so
strict clearance requires $|x|>1.70$ Å. Now even the probe bodies
stay on their own sides. This additional query leaves the original
two notebook observations unchanged.

## Which atoms face each pocket?

Both 1.4 Å pockets have all six atoms in their supporting tetrahedra.
Only atoms 1 and 2 can be touched from both sides. The left pocket
also reaches atoms 3 and 4, the right one atoms 5 and 6 (PDB serials).
The barrier at $x=0$ keeps a center at least 8 Å from the opposite
terminal pair. Contact would require a separation of just 3.1 Å.
The [worked query](../../../user/reading_topography.md#which-atoms-can-the-probe-touch)
returns zero-based indices and a possible point of contact on each
reachable atom.

The [local ownership study](local_atom_ownership.md) follows these
roles through narrower boxes, saved readback and supplied participant
labels. It also checks isolated and curved contacts.

## Where do the original detectors find pockets?

The two lateral pockets in the original OpenCASTp runs use the carbon
centers of A and C as their supports. This result holds at both probes
with the `literature` and `castp3` definitions. Each polyhedral volume
is 21.33 Å³. AlphaSpace2's original fixed-parameter run finds the same
two supports and gives an AlphaSpace volume near 21.33 Å³ for each.
The two volumes have their respective method definitions. The archive
records the versions and settings.
{download}`Original outputs <artifacts/separated_gates_v1/original_runs.json>`

| Measurement | 1.0 Å | 1.4 Å |
| --- | --- | --- |
| OpenCASTp, either definition | Pockets on A and C | Pockets on A and C |
| AlphaSpace2, fixed settings | Pockets on A and C | Same observation, independent of this sweep |
| Gate-to-gate route in those pocket reports | Unreported | Unreported |
| Historical local-capacity DFND | One wet group | One wet group |
| Strict shared-face DFND | A and C in one finite component | A and C in two finite components |
| Independent passage check | AB to BC via a continuous detour | The plane at $x=0$ separates AB and BC |

The matched receipt locates a free DFND witness inside each original
carrier. It records all-atom clearance of the polyline through
$(-4,0,1)$, $(-2,0,1.95)$, $(2,0,1.95)$ and $(4,0,1)$ Å at the smaller
probe. At the larger probe the complete independent hull certificate
agrees with the strict query's separation. The two original pocket
detectors contribute localized supports. Passage is an additional
measurement on those supports.

AlphaSpace2 also illustrates the effect of a reporting filter. The
archived adapter returns both original pockets with `min_vertices=1`
and returns zero with `min_vertices=20`. P2Rank was ineligible for
this nonprotein fixture. The original fpocket clustering diagnostic
and the unrun hosted services have their own availability records.

{download}`Matched supports and passage receipt <artifacts/separated_gates_v1/matched_passage.json>`

```bash
python -m devtools.benchlab.separated_gates_matched /tmp/separated-gates-matched.json
```

## Explore the case

1. [System and independent reference](system.ipynb) — rotate the input in MolSysViewer, inspect the two gates, follow a clear path and verify the exact component counts.
2. [DFND](dfnd.ipynb) — inspect the four cell capacities, both face capacities, the public feature and the physical hull patches.
3. [Original methods](comparisons.ipynb) — inspect the two lateral OpenCASTp and AlphaSpace2 pockets, the fpocket clustering diagnostic and the other cavity and channel results.

```{toctree}
:hidden:

system
dfnd
comparisons
region_transfer
local_moments
local_atom_ownership
```

## Shared coordinates

```python
import topomt as tpm

pdb = tpm.systems['separated_gates']['separated_gates.pdb']
```

All stages use this {download}`six-carbon PDB <../../../../../topomt/data/systems/synthetic/separated_gates.pdb>`.
The centers lie at integer coordinates in Å, so PDB precision preserves the
construction. The {download}`original observations <artifacts/separated_gates_v1/original_runs.json>`
retain the program versions, probe settings, output fields and diagnostics.
The [tube comparison](../tube_reference_comparison.md) examines the related
case of a colliding centerline in a tube that still admits a continuous path.
