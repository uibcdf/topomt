# How much of a shore does a wet feature cover?

**Step 2c · 17 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180)
and [#37](https://git.uibcdf.org/MolI/topomt/issues/37).** Baseline
`c4976461`. Follow [component reach](feature_shore_reach.md) with a
measurement on one polygon from the same parent and probe.

## Acceptance protocol

Fix one positive-radius `shared_faces` result and an incident shore ID.
Measure the polygon, local coverage, remote coverage, union and overlap
in nm². Keep all source regions separate from the target identity.
Bound the continuous sweep on one common partition. Require outward
intervals even if the requested full width cannot be met. Preserve the
original model, query and contacts. No volume or atomic role follows
from this measurement.

* On known planar sections test two unit balls a unit apart, disjoint
  and tangent disks, containment, duplicate contributions, reversed
  orientation and subdivision. Require enclosure of the analytic
  measures. Check the [spherical octant](sweep_refinement.md#known-area-and-volume)
  and two disconnected regions of a single power cell. Tightening
  either refinement must preserve the previous proofs.
* Compare the [two measured polygons](swept_union.md#two-measured-interfaces-and-their-dry-neighbors)
  on the original received molecular models, using the independent
  dry interface ID, pair of carriers and polygon coordinates. For the
  groove at 2.2 Å use interface 3 and target depths 12 and 14. For the
  tube at 1.4 Å use interface 1 and depth 12. Require intersection
  with both archived intervals and comparable or smaller widths.
  The groove must expose double counting if individual areas are added.
* Retain controls with a single carrier, only remote reach and two
  different parents. Test invalid inputs, explicit width in alternative
  area units, exact zero versus unresolved, typed usage, optional
  attribution and the reader example. Stop on scientific disagreement.
* Run serially on Ixtlilton at idle priority on one CPU with one
  numerical thread. Allow at most 4 GiB address space, 120 CPU seconds
  and 135 elapsed seconds per invocation. Keep builds disposable.

## What the interval means

Call `topo.get_feature_shore_areas(feature_id, piece_id=pid)` on the
same [face inventory](../../docs/content/user/reading_topography.md#how-much-surface-does-the-probe-cover).
The target is one polygon. For its component, `local_region_ids`
contains every region in the neighboring wet tetrahedron. The other
IDs in `sources` give the remote group. This table records eligible
sources and carrier atoms. It makes no assertion that each source
contributes positive area.

The [reader](../../topomt/dfnd/shore_areas.py) checks the original
query, parents, partitions, passage witnesses, incident polygon
and dry neighbor. Box separation and the strict reach decisions
can remove a region. A limiting contact at equality contributes zero
area. An unresolved reach decision retains the region for integration.
An empty group contributes exactly zero, including an absent remote
group in a single-carrier void. The separate reach query uses
`remote=None` to identify that absence.

The [integrator](../../topomt/dfnd/core/shore_area.py) uses the
[continuous enclosure argument](swept_union.md#bound-the-possible-centers).
Each power cell has admissible trial positions and an outer hull
for each contributing region. Optional source bisections split the
actual power cell at the midpoint of its widest remaining coordinate
span. Recover the owner of a new free vertex by following increasing
power to an original vertex. Keep parent witnesses and exclusions when
descending into the two children. A covered point can come from either
child. Excluding it requires excluding both children.

Order the target polygon consistently from its smallest vertex in
either orientation. Triangulate it as a fan and weight triangles by
the projection of each oriented area vector onto the total, divided by
the squared norm of the total. These weights are rational and sum to
one. Bound the total with a directed square root at 192 binary places.
Bisect longest edges using exact integer coordinates on a common scale
that includes every vertex denominator and the remaining factors of
two. At the budget limit, retain the whole undecided triangle in the
upper bound only.

For geometric tests, floor source and target coordinates on the same
grid with $2^{40}$ subdivisions per atlas unit. A difference of two
floors differs from the exact difference by less than one grid step per
axis. Shrink the trial radius by two steps after flooring it. One
admissible position covering all three vertices with this margin proves
coverage of the entire triangle. For exclusion, use the
[directional error bound](feature_shore_reach.md#filtering-remote-sources)
at the actual probe radius. The molecular model stays fixed.

On this **single** partition, use logical OR for the union and AND for
the overlap on both the definite and possible coverage flags. This
preserves the inclusion–exclusion identity separately for the two
area sums before outward binary64 rounding. Identical bounds do not
prove identical patches.

`depth` defaults to 12 and accepts 0–18. `source_depth` defaults to
0 and accepts 0–6. Both are maximum depths per branch. The ArgDigest
registry accepts a scalar nonnegative area quantity for `max_width`.
PyUnitWizard converts it explicitly to nm². Compare the **full**
outward interval width to the request separately for each of the
five measures. Equality passes. Without a requested width, only
exact values have an estimate. A satisfied request gives a midpoint
when the lower bound is positive. An interval starting at zero with
positive upper bound has no estimate. A missed request leaves both
endpoints visible with status `unresolved`. Neither depth guarantees
a particular width.

## Results and cost

The [regressions](../../tests/test_feature_shore_areas.py) check
analytic disk and lens formulas using independent interval bounds on
π and square roots. They cover a spherical octant, a barrier separating
two regions in one power cell and the case where three placements
cover three corners but leave the middle of the triangle open.
The six-site control gives positive remote coverage at 1/2 nm and
zero union at 1/16 nm for fixed expanded spheres on Python and Rust
graphs. A separate limiting contact gives zero even at target depth 0.

The two passage inputs use the [original molecular receiver](component_shore_reach.md#results-on-the-frozen-passages)
with the Python backend and positive-area dry adjacency. Join each
archived interface to the public contact by both carrier IDs and
all polygon coordinates. Interface 3 maps to piece 130 between
tetrahedra 139 and 148 in the groove. Interface 1 maps to piece 1
between tetrahedra 1 and 2 in the tube. These IDs refer only to these
specific captures. The respective faces use input atom indices
109, 113, 127 and 1, 6, 8.

Intervals below are rounded outward to six decimals in nm². At these
depths the local bounds equal the overlap bounds and the remote bounds
equal the union bounds. In the tube all four intervals agree.

| System and probe | Target depth | Source depth | Leaves | Union (nm²) | Overlap (nm²) | Elapsed (s) |
| --- | ---: | ---: | ---: | --- | --- | ---: |
| Groove 2.2 Å | 12 | 0 | 354 | [0.079497, 0.083552] | [0.068950, 0.071456] | 2.664 |
| Groove 2.2 Å | 14 | 0 | 809 | [0.080189, 0.082818] | [0.069724, 0.070953] | 2.811 |
| Groove 2.2 Å | 14 | 2 | 661 | [0.080238, 0.081648] | [0.069724, 0.070945] | 6.125 |
| Tube 1.4 Å | 12 | 0 | 284 | [0.021907, 0.024781] | [0.021907, 0.024781] | 8.040 |

The three depth-zero source runs fall within the original outward
reference intervals. The refined groove width of 0.0014090 nm²
reproduces the [source refinement study](sweep_refinement.md#cost-on-the-surface-groove).
The refined bounds also meet the worked request of 0.15 Å². Even the
two lower bounds sum to more than the 0.135 nm² face. A single
covered-area fraction for a whole feature cannot be inferred from
these selected faces.

Each time is one public call after capture, including support checks
and integration, on one idle-priority CPU in `MolI_dev@3.14`. Peak RSS
including preparation was 323132 KiB in the groove process and 313624
KiB in the tube process. These observations on a shared host do not
predict the cost of an entire feature or a protein. The reader adds
no integration to detection.

## Reproduction and scope

The [tests](../../tests/test_feature_shore_areas.py) use the archived
passage intervals and rerun the analytic checks. They do not repeat
the full independent passage integration. The [reference procedure](swept_union.md#controls-and-replay)
remains available for a new mesh or model. The example in the reader
guide starts from the PDB and selects the target by the defining atoms.

With the locked offline Rust companion, **146** selected source tests
passed in seven serial groups (25, 2, 31, 38, 12, 2 and 36). Use the
resource limits above for each command.

```bash
python -m pytest --noconftest --receptor=llm tests/test_feature_shore_areas.py -k 'not frozen' tests/test_swept_union.py tests/test_sweep_refinement.py
python -m pytest --noconftest --receptor=llm tests/test_feature_shore_areas.py -k frozen
python -m pytest --noconftest --receptor=llm tests/test_reading_topography.py tests/test_feature_face_contacts.py tests/test_feature_depth_profile.py
python -m pytest --noconftest --receptor=llm tests/test_feature_local_beaches.py tests/test_shore_bounds.py tests/test_component_shore_reach.py
python -m pytest --noconftest --receptor=llm tests/test_feature_shore_reach.py -k 'not tube'
python -m pytest --noconftest --receptor=llm tests/test_feature_shore_reach.py -k tube
python -m pytest --noconftest --receptor=llm tests/test_comparative_findings.py tests/test_reporting_protocol.py tests/test_public_projection_audit.py tests/test_dfnd_documentation.py tests/test_center_volume_balance.py
```

Ruff, targeted mypy, typed reader examples and the serial Sphinx HTML
build passed. The build used local documentation extensions through a
temporary path, warnings as errors and notebook execution disabled.
Full-suite, installed-artifact and platform checks remain for the
regular validation cycle. Continue [step 2c](wet_feature_delivery.md#2c-measure-body-reach-on-demand)
on the two dry tetrahedra. Multiple incident shores can refer to one
target, and a dry tetrahedron can have no shore at all.
