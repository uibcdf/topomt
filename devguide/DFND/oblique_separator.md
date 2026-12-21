# Recover a vertical separator orientation from wall support

This [BenchLab transfer](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/oblique_separator.md)
supports [#179](https://git.uibcdf.org/MolI/topomt/issues/179) and
[#180](https://git.uibcdf.org/MolI/topomt/issues/180). The selector
receives the model, the basin witnesses on opposite sides of the
wall at `y = 0` and the height window. It uses the native wall records
and first checks that the witnesses belong to the same finite DFN
component. Only the four centers of the displaced column are sheared
in the test input. This gives the column new in-plane orientation
while keeping the coordinates exactly representable in binary64.

## Plane search and verification

Enumerate the anchor bisector and vertical planes through pairs of
positive-area wall atoms in the height window. Keep planes separating
the two anchors and canonicalize the integer normal and its offset.
For a plane with horizontal normal $n$, equation $n\cdot(x,y)=c$,
and tangent $d=(-n_y,n_x)$, use the rational chart
$(x,y)=cn/D+td$, where $D=n\cdot n$. The induced squared distance in
the plane is $D(\Delta t)^2+(\Delta z)^2$. A sphere of radius
$R_i=r_i+r_\mathrm{probe}$ with center $a_i$ has squared section radius
$R_i^2-(n\cdot(a_{ix},a_{iy})-c)^2/D$.

Clip the transverse interval against the hull footprint. Extend the
circle sweep to the weighted metric and enclose roots for circle extrema,
pair intersections and footprint-edge contacts. The number of positive
gaps is constant on each certified open event band. At each band sample
check all gap witnesses and both basin witnesses with native horizontal
slice point location. Accept a reclosure only when the verified band
sequence contains a closed interval between two open bands. Rank by
the longest closure with interval comparisons and retain overlapping
scores as alternatives. Record a candidate whose witnesses disagree
with the native pieces as unresolved.

## Observations

All six pairs from the four wall atoms (source IDs 5, 6, 7 and 17)
propose the same plane, $4x+y=3/8$ with coordinates in nm. Of 30
proposals, 27 have no reclosure under the sweep, one is verified and
two remain unresolved. The latter have normals `(12, 5)` and
`(236, 107)`. Their line-gap witnesses do not have the required
membership in the native sectional pieces. The event bands on the
verified plane have 0, 0, 1, 2, 1, 0, 0, 1 and 2 gaps. The
reclosure interval spans about 0.094127 Å.

The independent reference obtains the three transition heights from
the sphere-pair quadratics in the sheared column's metric. It builds
and checks exact three-dimensional power-cell certificates for five
thin slabs and a capped volume. The slabs are separate, connected,
separate, connected and connected. The cap through the third slab's
central height of 3.046875 Å is connected, with two exterior openings.
The displaced axial control recovers its offset and normal `(1, 0)`.
The detached control has a finite interior DFN route and no reclosure
among its 45 proposals.

The result qualifies the search on one oblique column and the two
controls. Tests with more general anchor positions, nonvertical or
nonplanar walls and multiple verified planes remain open. Public
feature promotion requires a separate study.

## Reproduction

```bash
python -m devtools.benchlab.oblique_separator reference "$scratch/reference.json.gz"
python -m devtools.benchlab.oblique_separator observe "$scratch/python.json.gz" --backend python
python -m devtools.benchlab.oblique_separator observe "$scratch/rust.json.gz" --backend rust
cmp "$scratch/python.json.gz" "$scratch/rust.json.gz"
```

The run used TopoMT source at `8c11886d` plus this study, SciPy 1.18.1
with Qhull, NumPy 2.5.5 and Python 3.14.10 from `MolI_dev@3.14`.
The recorded Ackredit producer version comes from the editable
installation's metadata. On one idle-priority CPU on Ixtlilton, the
reference took 4.20 s and about 150 MiB peak RSS. The observations
include all three controls and took 6.09 s in Python and 5.84 s with
Rust clipping, each below 160 MiB peak RSS.

The focused checkpoint passed 52 tests, Ruff, mypy and the Sphinx
build. Both earlier sweeps replayed byte for byte. Full-suite and
Python matrix evidence belongs to the regular validation checkpoint.

| Artifact | SHA-256 |
| --- | --- |
| Oblique input | `cdb421e3b029688a50d688c8b0e7b283be3b2948eacc93c2be48e3545284e0f8` |
| Independent reference | `41b7424f6b0cdd41ec5d2b69633538f4799861e46d66c552d4531ad7a04bf5c9` |
| Python and Rust observations | `7c0cff7f1f73b46a2ad442cb41ad28318027c87e71a3299a8f95ea9dc8434791` |
| Rust clipping binary | `98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2` |
