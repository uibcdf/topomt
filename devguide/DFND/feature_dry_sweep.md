# Swept volume of one wet feature inside one dry tetrahedron

**Step 2c · 18 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180)
and [#37](https://git.uibcdf.org/MolI/topomt/issues/37).** Baseline
`49872bef`. Follow the [one-shore measurement](feature_shore_areas.md)
with a three-dimensional target.

## Acceptance protocol

Keep one finite wet parent, the original positive probe radius and
one full-dimensional dry tetrahedron fixed. Use its mesh row ID even
if it has no shore. Count the union of all eligible body placements
inside the cell once. For each incident shore of the parent, split
the **same** volume attribution by the wet neighbor and all other
carriers. The keys belong to the face inventory. A placement need
not cover the polygon to contribute to the volume. Exclude the ocean.

* Check the analytic lens and capsule, duplicate sources, exact plane
  cuts, an exhausted width request and an empty contribution. Test
  ownership with shared carriers and two shores on one dry cell.
  Use the [edge-only sealed control](sweep_refinement.md#a-body-can-reach-past-an-edge)
  to require a contribution of at least 5/432 nm³ when no shore exists.
* Match both [original targets](swept_union.md#two-measured-interfaces-and-their-dry-neighbors)
  by atom indices, neighboring cells and polygon. On the 2.2 Å groove
  use depths 15 and 17. On the 1.4 Å tube use depth 15. Require the
  union and shared volume to lie within the outward reference intervals.
  Test the [tighter volume study](sweep_precision.md#which-supports-and-how-precise)
  at target depth 12 and source depth 2. Require compatible intervals
  and the same pilot precision checks. Require exact zero in the two
  distant negative controls. Stop for review on scientific disagreement.
* Check alternative units, invalid or stale support, public types,
  source attribution, optional credit and Python and Rust graphs.
  Leave the mesh, center paths, atom roles and catalogue unchanged.
  A single target does not qualify the whole dry sum.
* Run each check on one idle-priority CPU in `MolI_dev@3.14` on
  Ixtlilton. Use one numerical thread, 4 GiB address space, 120 CPU
  seconds and 135 elapsed seconds per invocation. Split by target and
  refinement budget as necessary. Retire temporary builds after use.

## What the reader measures

Use [the worked example](../../docs/content/user/reading_topography.md#how-far-does-the-probe-enter-a-dry-cell)
or select a row with `state == 'dry'` from
`topo.dfnd.get_face_contacts()['cells']`. Keep the row on its original
mesh and query. For a parent with finite center component $C$, probe
radius $p$ and dry cell $T$, the call

```python
row = topo.get_feature_dry_sweep(feature_id, tetrahedron_id=tid)
```

bounds the volume of $T$ in `total` and the volume of
$T\cap\bigcup_{x\in C} B^\circ(x,p)$ in `union`. Both are in nm³.
This gives one term of the [past-beach sum](passage_sweep.md).
A single pose need not fill that volume. A sealed void supplies
admissible centers even when no path to the ocean exists.

The [reader](../../topomt/dfnd/dry_sweep.py) uses the same captured
`shared_faces` inventory as the area reader. Check all dry component
memberships and keys against the full-dimensional mesh and reconstruct
the selected dry cell to exclude any free center. Recheck the parent
joins and region ownership, including siblings in a split carrier.
Return its source map, dry cell atoms, result and mesh keys, structure,
probe, original attribution and the separate `component_analysis`
credit on completion. The Python integrator accepts captured graphs
from both backends. Detection does no extra integration.

Each incident wet carrier defines a local group with all its regions
in $C$. Pool all other carriers without a shore on $T$ in one last
group. Each polygon ID in `shores` selects one local group $A$ and
the union $B$ of all remaining groups, including other wet neighbors.
Read `local`, `remote` and `overlap` as volumes inside the same $T$.
The placement need not intersect the selected polygon. Two shores can
give different decompositions of the same cell. With no shore, the
last group still covers the entire parent and `shores` stays empty.

## Numerical checks

The [shared source tree](../../topomt/dfnd/core/body_sweep.py) retains
admissible placements and conservative outer enclosures from the
clipped power cells. Reject a carrier by a proven distance from the
target. A failed reach test on a polygon cannot exclude a volume.
Bisect the longest edge of a target simplex exactly, counting its
children with half weight. Test inclusion using one placement for
all vertices and exclusion against all surviving outer enclosures.

The [volume integrator](../../topomt/dfnd/core/dry_sweep.py) uses
[affine cuts](sweep_precision.md#using-part-of-a-boundary-tetrahedron)
on the remaining leaves. For these projections round both source and
target down on the same grid of $2^{40}$ subdivisions per atlas unit.
In each coordinate the difference incurs less than one grid step
of error, also under barycentric interpolation. Contract the radius
by two steps after rounding down for sufficient coverage. Expand it
by two steps after rounding up for necessary coverage. This covers
the Euclidean error even when the target needs rounding.

For one group use the admissible pose closest to the leaf centroid
among the retained trials. Interpolating squared distances to this
single pose gives a sufficient field. For necessity, minorize squared
distance to each surviving convex enclosure with an affine field.
Interpolate the minima at the four corners. This stays below every
field throughout the leaf. Clip each field at zero with rational
edge fractions, rounding the resulting lower and upper volume
fractions outward to multiples of $2^{-48}$.

For a union, take the largest group lower bound. Cap the sum of
upper bounds with the fraction allowed by the common necessary
field. For each local and remote pair use inclusion and exclusion
on that same leaf. With bounds $[L_X,U_X]$ for group $X$ and
$W=A\cup B$, the overlap lies in

$$
[\max(0,L_A+L_B-U_W),\ \min(U_A,U_B,U_A+U_B-L_W)].
$$

Accumulate dyadic counts on disjoint target interiors before scaling
by the exact determinant volume and rounding outward in nm³.
`depth` defaults to 12 (0–18) and `source_depth` to 0 (0–6).
Two budgets need not yield nested intervals. Each measurement retains
its interval. Equal endpoints give an exact value. Otherwise a midpoint
requires a positive lower bound and a satisfied explicit `max_width`
on the full interval, given as a volume quantity. A missed width
returns `unresolved` and `volume=None` without changing the budget.

## Results on 18 December

The [controls](../../tests/test_feature_dry_sweep.py) enclose the
analytic lens and capsule volumes and their unions. A tangency and
a tiny penetration indistinguishable on the rounded grid both retain
zero as a possibility. The sealed edge target has a positive lower
bound at least 5/432 nm³ for both captured backends. In the asymmetric
control, two shores and **three** source carriers contribute to the
analysis. An initial test incorrectly assumed that the two neighbors
exhausted the parent. The [independent placement](../../tests/test_component_shore_reach.py)
in carrier (0, 1, 2, 5) reaches target (0, 2, 3, 4) around the edge
(0, 2). The upper neighbor misses. At depth 10 the other neighbor's
local and remote lower bounds together exceed the union upper bound.

Use the [frozen passage inputs](sweep_precision.md#which-supports-and-how-precise),
Python graph, one worker and positive-area dry adjacency.
The groove target (109, 111, 113, 127) has row 148 and piece 130.
The tube target (0, 1, 6, 8) has row 2 and piece 1. Match the original
reference by the wet and dry carriers and exact polygon, independently
of the archived interface numbering. Both distant controls, rows 550
and 35 respectively, have exact zero sweep at target depth zero.

At target depth 12 the following intervals are rounded out in Å³.
Times cover one public call on a captured result, including support
checks. Peak RSS for the process including model preparation was
324316 KiB for the groove and 322644 KiB for the tube.

| System and probe | Source depth | Union | Overlap | Leaves | Elapsed (s) | CPU (s) |
| --- | ---: | --- | --- | ---: | ---: | ---: |
| Groove 2.2 Å | 0 | [7.57725, 7.94332] | [5.99837, 6.21631] | 1721 | 4.888 | 4.861 |
| Groove 2.2 Å | 2 | [7.59250, 7.78481] | [6.03569, 6.20735] | 1691 | 14.700 | 14.653 |
| Narrow tube 1.4 Å | 0 | [0.048548, 0.049375] | [0.047690, 0.049050] | 645 | 9.276 | 9.252 |
| Narrow tube 1.4 Å | 2 | [0.048564, 0.049346] | [0.047731, 0.049048] | 645 | 23.893 | 23.795 |

At source depth 2 both unions intersect the archived affine bounds
and satisfy $U-L\le\min(0.5\ \mathrm{Å}^3,V_T/20,L/10)$.
At source depth 0 and target depth 15 (also 17 for the groove),
union and overlap fall within the archived whole-leaf bounds.
The tests compare to retained reference results. They do not repeat
the full validator study. The small gain from source refinement on
the tube and the cost on both systems support keeping it optional.
These individual timings cannot predict whole-feature cost.


## Reproduction and remaining work

With the offline Rust companion, **115** selected tests passed in
seven serial groups (10, 2, 1, 2, 33, 31 and 36). Keep the resource
limits from the protocol. Select the following groups in order.

```bash
python -m pytest --noconftest --receptor=llm tests/test_feature_dry_sweep.py -k 'not frozen and not refined'
python -m pytest --noconftest --receptor=llm tests/test_feature_dry_sweep.py -k 'frozen and 15'
python -m pytest --noconftest --receptor=llm tests/test_feature_dry_sweep.py -k 'frozen and 17'
python -m pytest --noconftest --receptor=llm tests/test_feature_dry_sweep.py -k refined
python -m pytest --noconftest --receptor=llm tests/test_feature_shore_areas.py tests/test_swept_component.py tests/test_swept_union.py tests/test_sweep_refinement.py
python -m pytest --noconftest --receptor=llm tests/test_reading_topography.py tests/test_feature_face_contacts.py tests/test_feature_depth_profile.py
python -m pytest --noconftest --receptor=llm tests/test_comparative_findings.py tests/test_reporting_protocol.py tests/test_public_projection_audit.py tests/test_dfnd_documentation.py tests/test_center_volume_balance.py
```

Ruff, the Topography typing contract, targeted mypy, offline findings
and index checks and serial Sphinx HTML with warnings treated as errors
passed. The build used temporary links to missing documentation
extensions from the local Python 3.14 `topomt-dev` environment.
The reader examples ran in pytest. Full notebook execution, the
complete suite, installed artifacts and platform checks remain for
the regular validation checkpoint.

Continue [step 2c](wet_feature_delivery.md#2c-measure-body-reach-on-demand)
by reusing partitions across dry cells. Verify support and the
aggregate interval first on the small controls and then on the frozen
passages. Keep both the 38 reached cells without a shore and the 33
zero-volume cells with a shore as independent targets for that check.
