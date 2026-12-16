# Shape, openings and the wall that a probe encounters

**14 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180) ·
[#179](https://git.uibcdf.org/MolI/topomt/issues/179)**

The [protocol](../../docs/content/benchlab/synthetic/surface_groove/shape_protocol.md)
fixes axes, two grids, tolerances and predictions. This is BenchLab
evidence on supplied cases. Registration and the native DFND query
are unchanged.

## Why two different areas?

Keep the original closed atom-center hull. The available probe centers
form a region bounded by free portions of its planar hull and by parts
of the expanded spheres. A wet patch inside the hull can transmit a
probe between regions. Only a physical hull opening contributes to
the open boundary area $H$. The moving spherical boundary contributes
wall area $W$. Both have units of nm² in the archives. The quotient
$H/(H+W)$ is dimensionless. It gives no probability of passing through a
mouth or residence time. The wall is a locus of limiting center positions
under strict contact exclusion.

## Measuring the curved boundary

Use the same clipped power cells, free vertex labels and oriented planar
triangles as for [volume moments](local_moments.md). On site $i$'s cell
the sign of the minimum power distance is determined by the sphere
of radius $\rho_i=R_i+r$ centered at $a_i$. Restrict the cell to one
free component. Denote that volume by $V_i$. For each planar face
piece let $A_f$ be the area outside the expanded ball, $n_f$ the unit
outward normal and $h_f=(x-a_i)\cdot n_f$ for any $x$ in the face.

The field $x-a_i$ has divergence 3. On the spherical wall the normal
out of the **free** space points toward $a_i$. Its flux density is
$-\rho_i$. Hence

$$
W_i = \frac{\sum_f h_f A_f - 3 V_i}{\rho_i}.
$$

Use every planar face in the sum, including internal power boundaries.
They contribute to the integral identity but only true hull planes
contribute to $H$. A radial split of a plane with multiple owners assigns
the free triangles as in the moment calculation. An atom can face several
components, with a separate contribution to each. The implementation
sums the **signed** terms for each component and source atom before
enforcing nonnegative area. Duplicated centers and nonpositive expanded
radii are rejected. An unresolved interval cannot be used to assign a
positive contact. Retain the original atom identities even when testing
geometry alone. [Implementation](../../devtools/benchlab/exposed_walls.py)

Verify $H$ a second way. Rebuild every hull triangle's planar power
cells from its source atoms. Match the exact free witnesses to the
registered parent's patches. Cut the planar pieces by the stated bands
before integrating the exterior of the controlling disk. Each patch
belongs to exactly one physical opening. Match the uncut and shifted
totals to that opening. Match their sum on each component to the hull
planes of the three-dimensional cells. This catches grouping and
geometric partition errors. Both routes share the disk-area primitive.
The analytic tests of that primitive and the earlier independent
path and topology controls remain necessary.
[Band integration](../../devtools/benchlab/opening_bands.py)

The [wall section replay](wall_sections.md) cuts the three-dimensional
cells on the same two grids. It recovers free hull by band and wall
area by atom and distinguishes volume available to the center from
area touched on the atom.

## Controls for the area calculation

- The [sector test](../../tests/test_exposed_walls.py) uses a regular
  tetrahedron with rational coordinates. Four disjoint spherical sectors
  of solid angle $3\arctan(\sqrt{8})-\pi$ reproduce the expected areas.
  Scaling to 2.50 Å expanded radius gives the 13.78214 Å² control in the
  [probe plan](probe_thermodynamics_and_kinetics.md#wall-area-from-the-change-in-habitable-volume).
  Simpson integration is exact for the quadratic area on the disjoint
  interval and agrees with the difference of the independently computed
  endpoint volumes. The small vertex gets $21^2/(21^2+3\times25^2)$ of
  the wall when its radius is reduced to 21/25 of the others.
- A cube of side 4 nm tests radii 1, 2 and 2.1 nm. For $h=\max(0,\rho-2)$,
  three quarter caps of height $h$ must be removed from each exposed octant.
  This gives $\pi(\rho^2-3\rho h)/2$ per vertex. In these tests the caps
  are disjoint. Volume and the disjoint or tangent free hull also have
  analytic controls. These are geometric tests. Chemical labels and
  discontinuous changes of support require separate tests.
- The [band tests](../../tests/test_opening_bands.py) cover a blocked
  disk across both grids, a whole face lying on the cut and an inclined
  face for which projected area would give the wrong answer.

## What changed in our interpretation?

At 1.4 Å the maximum spread of centers in the groove and tube differs
by only about 0.03 Å. Elongation alone cannot distinguish a long open
depression from a tube. At this probe, the well has **more** open area
as a fraction of its boundary than the groove, even though its absolute
opening area is smaller. The distribution of $H$ helps resolve the
difference. A single opening extends through the middle of the groove,
whereas both tube openings lie at the ends. A closed side wall also
needs the [independent coverage check](../../docs/content/benchlab/synthetic/local_exits_and_walls.md).
The [reader and measurements](../../docs/content/benchlab/synthetic/surface_groove/opening_shape.md)
include both grid offsets, both probes on each structure and the two
separate remnants of the well. The larger remnant's centroid overlaps
source atom 89, while the verified position B inside it still admits a
probe.

Keep the topological family, ability to trap a larger probe at a fixed
position and spatial description separate. The [paired cube study](lattice_exposure.md)
under #180 matches all 49 physical openings on both lattices. It includes
the oblique face of the regular hull and preserves the original parent and
child policy. A nonzero global wall area alone
cannot prove a laterally enclosed corridor. Discuss any promotion with
the maintainer. Test curved, partially covered and deep depressions before
proposing a generic morphology threshold. The supplied axes are part
of the controls. The method has not inferred them from an unknown surface.

## Reproduce

Run `python -m devtools.benchlab.opening_shape CASE PROBE NEW_PATH.json.gz`
once per row. The [tests and archive identities](../../tests/test_opening_shape.py)
check both backends against the registered probes and source positions.
The complete integrations run in Python. Each replay rebuilds the strict
query, compares parent, opening and patch identities, rechecks centroid
ownership and calculates the shape from the archived moments. It
checks the stored area sums. To repeat the full integrations, supply new
output paths and compare the numerical bounds, keeping each run's own
software attribution. The tube uses the molecular reader's own radii and
the same source indices. Both forms of the model pass the original path.

Two additional checks compare the molecular tube volumes against the
independent volume receipts. The reader increases each atomic radius
by one binary64 step. The lost volume is nonnegative and no larger
than the sum of the complete spherical shell volumes. Bounding
$4\pi/3$ by $88/21$ gives conservative limits of about
$2.69\times10^{-15}$ and $3.05\times10^{-15}$ nm³ at 1.2 and 1.4 Å.
The measured losses are about $1.91\times10^{-17}$ and
$1.05\times10^{-17}$ nm³ respectively.

| Case | Probe (Å) | Elapsed s | CPU user s | Peak RSS KiB |
| --- | ---: | ---: | ---: | ---: |
| `blind_well_d6_r6` | 1.4 | 53.27 | 51.67 | 299228 |
| `blind_well_d6_r6` | 2.2 | 33.96 | 33.27 | 296892 |
| `surface_groove` | 1.4 | 48.44 | 47.18 | 298908 |
| `surface_groove` | 2.2 | 37.30 | 36.21 | 298420 |
| `straight_tube_narrow_dense` | 1.4 | 153.30 | 151.20 | 299504 |
| `straight_tube_narrow_dense` | 1.2 | 169.31 | 167.64 | 299316 |

Measurements on Ixtlilton in `MolI_dev@3.14` used one CPU with idle
scheduling and individual limits of 300 CPU seconds and 2 GiB of
address space. The 78 focused geometry, moment, shape and ownership
checks passed in 122.56 s with 352000 KiB peak RSS. Strict query
replay used a Rust wheel built separately in scratch. The general wall study
still needs localized supports, an independent overlapping-shell
control and volume-loss checks beyond the simple analytic sectors.
Neither full development plan advances a complete stage.

The two additional tube volume checks and 73 tests of reference
volumes, the reader, attribution, reporting and documentation bring
this checkpoint to 153 focused tests. Ruff, bounded mypy, both
development indexes and a strict one-worker Sphinx build passed.
Running the downloaded notebook with the six downloaded archives
reproduced the text and PNG byte for byte. Full-suite, packaging and
platform checks remain on the [standard checkpoint route](../forgejo_receiving_2026_11_20.md).
