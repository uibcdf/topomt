# Checked paths in straight and bent channels

**14 December 2026 · [Forgejo #179](https://git.uibcdf.org/MolI/topomt/issues/179) · [Spatial step 4](spatial_characterization_itinerary.md#4-follow-a-corridor) · Partial**

The [BenchLab study](../../docs/content/benchlab/synthetic/two_chamber_tube/axial_path.md)
and [offline notebook](../../docs/content/benchlab/synthetic/two_chamber_tube/inspect_axial_path.ipynb)
separate passage, radius along a candidate and the best possible
radius between openings. These are development measurements. The
public classification, region graph and assignment of features are unchanged.

## Evidence and its order

1. [First protocol](../../docs/content/benchlab/synthetic/two_chamber_tube/axial_path_protocol.md)
   (`e14b407`). Reuse the two selected four-ring cases, both meshes,
   three probes and the two earlier abstentions. All twelve strict
   Python observations match fresh checked topology certificates.
   At eight open observations the support means recover the exact
   analytical axis without supplied landmarks. At four closures both
   ends still fit and the partition separates them. The minimum is
   reached at 0.5 nm on a 1.5 nm route. The four ties and capacity
   agree even when the throat moves inside node 7. The bend rejects
   both direct chords at 1.4 Å, including the mean-support proposal.
   The supplied ten-segment route passes. It fails at 3 Å where no
   component has two openings.
2. [Distance protocol](corridor_bend_protocol.md) (`f01ee07`), after
   seeing the bend. The 120-node channel has 55 interior crossings
   between its terminal sets. Reuse the two BFS fields from the
   original interior graph. Distances $a,b$ to the ends give progress
   $(a-b+55)/110$. Distances alone cannot distinguish all lateral
   alternatives. The one- and two-segment candidates fail. Four
   segments give 1.48406 Å and eight give 1.76424 Å. The chosen
   exit limits the latter at atoms 141 and 142. Opening witnesses
   depend on the mesh. No supplied point participates in selection.
3. **Post-selection diagnostic.** Substitute just the two reference
   endpoints, matching their opening IDs. This increases the limiting
   radius to 1.83188 Å. Now atom 56 limits the probe at 8.22437 Å
   from the start. The supplied bend reaches 2.75288 Å with the
   same limiting atom at 8.17788 Å. The 0.92100 Å gap is specific
   to these two paths. The supplied bend gives a feasible lower
   bound on the best capacity, with no proof of optimality.
   The automatic candidate is a route seed. The example has been
   used for development and cannot serve as an unseen test.

## Numerical contract

For path $P$ and original balls $(c_i,R_i)$, define

$$
C(x)=\min_i (\|x-c_i\|-R_i),\qquad
C(P)=\min_{x\in P} C(x).
$$

The residual margin is $C(P)-r$ for query radius $r$. Require
$C(P)>r$ in the convex support. A negative signed value is meaningful.
$C(x)$ measures a sphere against the atomic surfaces. A disk in the
plane of allowed centers at fixed probe radius measures a different
object. The hull limits center positions, including the endpoints.

[Measurement code](../../devtools/benchlab/corridor_path.py) projects
each atom onto every closed segment and compares algebraic clearances
before rounding. It records every tied atom and arc position. Adjacent
segments can share a limiting endpoint. All decisions use the received
coordinates and the actual proposed path. The only trial quantization
is the registered rounding of interior graph averages. Each complete
segment also passes the reference validator's independent collision
predicate. Length, clearance and arc-position intervals have width at
most $10^{-12}$ nm, tortuosity at most $10^{-12}$ dimensionless.
An unresolved sign at reporting precision does not override an exact
collision decision. Repeated adjacent points and closed routes are
outside this open-path contract.

Clip the segment against every full-dimensional tetrahedron. Keep
all point events and open spans separately. Within a span the incident
carriers are fixed. A checked free segment cannot switch connected
pieces inside one such carrier. Test an interior point, both adjacent
events, local incidence and component ownership. Only actual opening
patches contribute terminal owners. At the right end of the original
mesh four regions touch the point and only two own exit patches.
Reverse every accepted study path and check the full reversed sequence
with $t\mapsto 1-t$. These checks do not infer an order among
simultaneous contacts or a unique path in a branched graph.

## Next experiment under #179

**Follow-up, 14 December 2026.** The [fixed-end investigation](transverse_centering.md)
now covers the first section search, two tangent scales and a
continuous deformation check. The [next experiment](transverse_centering.md#next-experiment-under-179)
addresses endpoint selection. The broader design below remains the
reference for later transfers and comparisons.

[HOLE](https://pubmed.ncbi.nlm.nih.gov/9195488/) uses Monte Carlo
simulated annealing to place a variable sphere.
[CHAP](https://pmc.ncbi.nlm.nih.gov/articles/PMC6699600/) optimizes
the radius in transverse planes using Nelder–Mead and fits a spline.
These papers motivate the comparison. Neither program ran here.

- Freeze the terminal pair, reference route and numerical tolerances.
  Separate a fixed-end refinement from the search over each opening.
  Compare against the unchanged eight-segment seed. Use the known
  square sections first. Reserve a distinct curved passage for transfer.
- Estimate tangents at several arc-length scales. In each transverse
  plane follow the connected free aperture containing the seed.
  Keep alternatives where the plane intersects a second arm. Preserve
  the chosen branch and abstain on unresolved switching or empty cuts.
- Maximize $C(x)$ within that aperture. For deterministic search use
  the previous point as a starting candidate. For a cell within
  distance $\rho$ of $q$, $C(q)+\rho$ bounds every possible value
  above because distance and its lower envelope are 1-Lipschitz.
  Use outward bounds, prove aperture membership and refine ambiguous
  cells. Preserve unresolved ties. Set and record a stopping gap.
- Check every new segment before accepting a move. Stationwise maxima
  can give a colliding or less capacious connecting segment. Keep a
  verified incumbent, refine near the true segment minimum and report
  length and bending separately. Any smoothing needs its own continuous
  clearance check. Compare the located constriction with atom 56 and
  both reference profiles. Keep multiple branches and circuits.
- Record graph construction, seed search, optimization and full
  verification separately. For matched external runs align radii,
  coordinates, support, orientation and endpoint policy. Retain each
  tool's raw results, repeat random seeds and evaluate all paths with
  the same segment checker. Compare precision and cost at equivalent
  accuracy before making a performance claim. An optional stochastic
  control can help diagnose a local optimum.

The [remaining itinerary](spatial_characterization_itinerary.md#4-follow-a-corridor)
also calls for a helix, a closed ring, transverse areas, wall attribution,
taper and distal-throat controls. Keep the two Y cuts and automatic
chamber limits open.

## Reproduction and cost

In the source checkout use a single worker and a fresh scratch output.
The [runner](../../devtools/benchlab/axial_path.py) checks the input
hashes, selected probes, graph identities and reference certificates.
The [archive](../../docs/content/benchlab/synthetic/two_chamber_tube/axial_path_v1.json.gz)
retains provenance and trial failures. Compare scientific fields on replay.
The recorded attribution also binds the producer version.

```sh
python -m devtools.benchlab.axial_path "${TMPDIR:?choose scratch}/axial_path_v1.json.gz"
python -m pytest -q tests/test_corridor_path.py tests/test_axial_path.py
```

On Ixtlilton in `MolI_dev@3.14` with one CPU the complete archive took
50.82 s elapsed, 47.75 s user CPU and 317960 KiB peak RSS. In a separate
in-process timing on the 1.4 Å bend, one strict Python Topography call
took 3.54 s of process CPU. With that graph and the model already
available, five timed calls to `distance_trials` took 0.640 to 0.642 s
each, median 0.640 s of process CPU. This includes construction and
all-atom measurement of all four proposals. It excludes independent
topology, detailed passage replay and the matched-end control. Timing
one small system does not establish throughput for other systems.

The focused path, throat, shape and attribution checks passed 61 tests
in 64.57 s elapsed with 331044 KiB peak RSS. All 28 documentation and
reporting tests passed. The single-worker strict HTML build used the
offline Sphinx extensions in the Conda cache. The build reproduced
all three downloads. Executing the five
downloaded cells in isolation reproduced the text and plotted figure.
Rust parity, full suite, release and support-matrix checks remain
outside this checkpoint.
