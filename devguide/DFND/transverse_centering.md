# Deterministic centering of a fixed-end corridor

**14 December 2026 · [Forgejo #179](https://git.uibcdf.org/MolI/topomt/issues/179) · [Spatial step 4](spatial_characterization_itinerary.md#4-follow-a-corridor) · Partial**

[BenchLab results](../../docs/content/benchlab/synthetic/two_chamber_tube/centering.md)
and the [standalone notebook](../../docs/content/benchlab/synthetic/two_chamber_tube/inspect_centering.ipynb)
extend the [distance proposal](corridor_paths.md). The prediction
[protocol](../../docs/content/benchlab/synthetic/two_chamber_tube/centering_protocol.md)
was committed at `c49f327` before measurement. The endpoint certificate
is a post-selection observation. This is an internal experiment on
synthetic cases. The strict graph, public API, drawing skeleton and
`Topography` assignments are unchanged.

## What the evidence supports

- **Four rings.** At 2.15 Å the 28 axial sections preserve their
  supplied centers and contain the analytic maxima in their bounds.
  All four off-axis starts, displaced 0.01 Å in the limiting plane,
  finish about 0.00055 Å from the axis. That position error comes
  from this control. The optimization tolerance only bounds radius.
- **Bent tube.** Use the strict 1.4 Å graph and the previous
  seven interior points. The matched endpoints were supplied, so
  the path is only partially automatic. All 44 interior trials across
  the four refinements resolve their sections, pass the complete
  segment tests and admit a filled strip. Seven more sections resolve
  with the graph's original endpoint witnesses. At these witnesses
  the exit remains limited by atoms 141 and 142 at 1.76424 Å.
  Retain the original route in that control. At 3 Å the earlier
  whole-space reference has no admissible pair. Do not start a route.
- **Selected passage.** With the matched ends, the minimum spherical
  clearance increases from 1.83188 to 2.88645 Å. The supplied
  ten-segment comparison gives 2.75288 Å. Both orientations of the
  selected route agree with the original opening pair (2, 3) on
  component 1 of the 1.4 Å DFN. This verifies the new passage
  sequence in its own right. Moving a center can change the sequence
  of tetrahedra. The strip checks the deformation between paths.
- **Sensitivity.** Both eight-segment routes remain limited by atom
  56. With midpoints and span one the minimum moves to the entrance
  at atom 2. Span two gives 2.88592 Å at atom 79 inside segment 8
  (zero-based). The exact candidate ranking does not establish an
  advantage of one tangent estimator. The 0.00053 Å difference is
  below the station search tolerance. Spacing and span are measured
  on this seed, with no fixed arc-length resampling or smoothing.

## How the check works

The [solver](../../devtools/benchlab/transverse_center.py) freezes a
secant with components rounded to multiples of $2^{-30}$ nm. It takes
the cross product with the least aligned Cartesian basis vector and
forms a second perpendicular vector. Each integer vector $v$ is scaled
by $2^{30}/\lceil 2^{30}\|v\|\rceil$. The two axes remain exactly
orthogonal. Normalize the secant sign before constructing the frame.
Use the exact seed and nominal 0.4 nm half-width. An integer lattice
with $2^{18}$ steps per half-width represents the dyadic subdivision.
It indexes rectangles covering the continuum.

For atom $i$, the square of the distance in this frame separates
into two convex quadratics. Over each closed rectangle $B$, its
maximum occurs at a corner. Thus

$$
\max_{x\in B} C(x) \leq
\min_i\left(\sqrt{\max_{v\in\mathrm{corners}(B)}\|v-c_i\|^2}-R_i\right).
$$

The farthest corner can differ by atom. Scale the geometry to integers,
take the minimum squared distance within each radius class before the
square root, round roots down for sampled lower bounds and outwards
for upper bounds. Discard rectangles wholly outside one hull halfspace
or strictly below the best sampled value. Only samples in the hull
contribute to the lower bound. Keep a covering set of surviving cells
as `[i,j,h]` with lattice center $(i,j)$ and half-width $h$. Overlapping
regions of possible maximizers are retained. A single representative
does not establish uniqueness.

The square may intersect multiple free apertures. Prove that all four
edges are covered by excluded or exterior subedges, then require a
strict straight connection in the plane from seed to candidate.
Every path leaving the square in that plane would have to cross an
excluded edge. The upper bound across the whole square therefore
applies to the seed aperture, and the candidate gives an attainable
lower bound in it. If another aperture wins the search, a direct
connection fails, the perimeter cannot be proved closed, or the gap
exceeds $10^{-4}$ nm, abstain. The stored bounds in a failed perimeter
test only describe the finite search window. A failed direct segment
does not disprove connectivity by a curved path.

For each old edge $ab$ and replacement $cd$, test closed triangles
$abd$ and $acd$. Test all sides against all atoms. For an interior
projection onto the triangular plane compare the squared plane
distance with the squared sum of radii. A degenerate triangle is
covered by its edges. This constructs a continuous deformation
fixing both ends, inside the convex hull and clear at the query
radius. It need not preserve a chosen sequence of mesh faces or
supply a valid deformation at larger radii.

## Independent fixed-end bound

[The checker](../../devtools/benchlab/endpoint_bound.py) requires
uniform atomic radii $R$, the original endpoints from the frozen
bend and a path contained in the hull. Let $D^2$ be the squared
distance from the entrance to atom 2. Every route shares this point.
For each segment and atom form $f(t)=d^2(t)-D^2=At^2+Bt+C$ on
$[0,1]$. Check both endpoint values. If $-2A<B<0$ also require
$4AC\ge B^2$. These exact rational inequalities pass for all
2,304 pairs. Hence the selected curve attains the upper bound
$\sqrt{D^2}-R$ on the minimum available radius over all routes
with these endpoints. Strict probe passage excludes equality.

The independent validator also accepts every segment at the lower
of the two adjacent binary64 radii around the limit and rejects
the entrance at the upper. The notebook recomputes minimum squared
distances by projection. These statements concern the received
numerical model. They imply neither that the route is unique nor
that the entrance is a constriction when its point is free to move.

## Next experiment under #179

**Update, 14 December 2026.** The [automatic endpoint and cut study](automatic_corridor.md)
completed the square and bend controls below. Transfer remains open.

Recover endpoints without the supplied curve. Start with the four
square rings, then the bend with its original two openings. Keep
the original trial seeds and the matched-end diagnostic separate.

1. Bind each mouth to the union of its original free patches on
   the hull. Preserve the original component, seams, face ownership
   and all ties. Bound the best available radius over each opening.
   A bound on the weaker opening bounds all paths between the two.
2. Compare candidates on distinct faces of a mouth, including edges
   and shared vertices. Require a continuous free attachment to
   the original route. A large endpoint radius may force a narrower
   connecting segment. Check that tradeoff explicitly.
3. Retain unsuccessful trials. Claim a best possible minimum only
   when a complete candidate closes an independently justified bound.
   Revisit a held-out curved system before choosing general parameters.
   The helix, torus, section areas, walls, alternative routes and
   competing Y cuts remain open under the spatial itinerary.

## Replay

The [runner](../../devtools/benchlab/centering_study.py) binds the
frozen graph, parent routes, protocol, probe, catalog PDB and hull.
It saves rational values in nm, per-section bounds, the candidate
geometry, narrowest positions, actual spacings, proof and both
physical model hashes for the neighboring probes. The [archive](../../docs/content/benchlab/synthetic/two_chamber_tube/centering_v1.json.gz)
retains producer attribution. Compare scientific fields separately
from producer metadata when rerunning.

```sh
python -m devtools.benchlab.centering_study "${TMPDIR:?choose scratch}/centering_v1.json.gz"
python -m pytest --receptor=llm -q tests/test_transverse_center.py tests/test_endpoint_bound.py tests/test_centering_study.py
```

Use an existing task scratch directory for `TMPDIR`. On Ixtlilton in
`MolI_dev@3.14`, one idle-priority CPU took 30.82 s elapsed and
30.06 s user CPU, with 305292 KiB peak RSS for the complete run.
The four matched trials used 1.68, 1.71, 3.41 and 3.51 s of process
CPU in registration order, including search, path measurement and
strip checks. The complete run also includes the other controls,
DFN reconstruction and passage replay. These are individual timings
on a development case. No external method was timed or executed.

## Local qualification

The 103 focused tests passed in 80.81 s elapsed with peak RSS of
366016 KiB. They include the search, exact endpoint check, a hidden
wall between two clear paths, false section connections, unresolved
budgets, mixed radii in an oblique plane, the previous routes and
throat controls, attribution, reporting and documentation. Two archive
runs agreed on every pre-certificate field. Ruff and the targeted mypy
checks passed. The strict single-worker HTML build used offline Conda
extensions. The three downloads matched their sources and all five
cells reproduced the text and figure byte for byte in an isolated
folder. Recheck method transfer and any Rust implementation under
[#179](https://git.uibcdf.org/MolI/topomt/issues/179). Full-suite,
package and platform qualification remain separate through the
[normal validation cycle](../forgejo_receiving_2026_11_20.md).
