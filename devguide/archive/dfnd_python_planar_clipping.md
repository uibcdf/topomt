---
summary: Reduce rational arithmetic in planar clipping for ordinary Python DFND queries.
issue: https://git.uibcdf.org/MolI/topomt/issues/162
status: resolved
opened: 2026-12-03
closed: 2026-12-03
severity: medium
verification: measured
area: [dfnd, performance]
guard: tests/test_dfnd_support_filters.py::test_planar_integer_clipping_matches_rational_cells_at_tangencies_and_tiny_offsets
normative:
blocked_by: []
supersedes: []
---

# Exact planar clipping in the ordinary Python installation

## Geometry

A segment or planar polygon keeps its cyclic order when clipped by a power
bisector. Encode a vertex as $A=(X,Y,Z,D)$ with $D>0$. For a plane
$n\cdot x=b$, its signed height has numerator $u=n\cdot(X,Y,Z)-bD$.
For an edge $AB$ whose heights $u,v$ have opposite signs, the intersection
is represented by $uB-vA$. Divide all four integers by their signed common
divisor to recover a primitive point with positive denominator. A zero
height retains the original vertex. Empty cells, tangent segments and
singletons can all occur. After the last cut, convert surviving points to
Cartesian coordinates once per distinct vertex on the support. The exact
Cartesian order still determines the canonical region witness.
[Planar implementation](../../topomt/dfnd/core/_homogeneous.py)

The tetrahedron equal-power point also admits a positive common denominator.
The two dry bounds compare integer numerators before constructing that
Cartesian point. Both routes still apply strict clearance to every surviving
power cell. These changes introduce no tolerance or sampling parameter.
[Tetrahedron classification](../../topomt/dfnd/core/probe_regions.py)

## Whole-query measurements

Three paired runs on each protein used the ordinary one-core route.

| Protein | Previous median | New median | Time saved |
| --- | ---: | ---: | ---: |
| 1CRN | 19.15 s | 9.91 s | 48.2% |
| 2LYZ | 67.18 s | 36.60 s | 45.5% |

Restoring only the previous Cartesian clipper to the new Python source took
19.61 s on 1CRN and 67.31 s on 2LYZ in separate single trials.
These measurements identify the planar clipping work as the main source of
the observed Python speedup.

Both runs in each pair start a fresh Python process on CPU 14, with the
same model, exact input, atom mapping and study driver. The ratios describe
two fixed frames at a probe radius of 1.4 Å. [Inputs, source revisions and raw measurements](../DFND/corrections/shared_support_workers_2026_12_03.json)

The planar regression compares every retained vertex and edge with the
previous rational clipping algorithm. It includes rational polygon corners,
intersections offset from contact by $2^{-90}$, repeated clipping, a tangent
segment, a singleton and the empty cell. The existing face controls also
bracket a true geometrical closure within $2^{-75}$ of the critical radius.
The 183 local validator profiles, six tube profiles and both public protein
queries passed, including complete wet connectivity and dry-bank checks.
[Independent and molecular controls](dfnd_shared_supports_workers.md#physical-and-numerical-checks)

## Replay

Use the baseline source and the new source in separate checkouts with the
same Python environment. Run each command in a fresh interpreter. The
default reached by these commands is the ordinary Python implementation.

```bash
python -m devtools.benchlab.protein_shared_faces --system 1crn --check
python -m devtools.benchlab.protein_shared_faces --system 2lyz --check
python -m devtools.benchlab.check_shared_faces catalog
python -m devtools.benchlab.tube_shared_faces --check-record
```
