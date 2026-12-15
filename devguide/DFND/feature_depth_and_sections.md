# What reaches the reader from a strict DFN?

**14 December 2026.** [Component analysis #194](https://git.uibcdf.org/MolI/topomt/issues/194),
[wall evidence #180](https://git.uibcdf.org/MolI/topomt/issues/180)
and [channel junctions #179](https://git.uibcdf.org/MolI/topomt/issues/179).
This delivery joins two parts of [stages 5 and 6](feature_and_motif_development_plan.md#6-review-and-deliver-each-result).
The new depth query is public. The transverse estimator stays in BenchLab.
The classification and registration rules are unchanged.

## From a feature ID to an opening

Use [the reader's example](../../docs/content/user/reading_topography.md#how-deep-is-a-pocket-and-what-if-there-is-no-exit)
for a pocket between two voids. The [public projection audit](../../docs/content/benchlab/synthetic/public_projection_audit.md#depth-and-opening-ownership-across-features)
covers two lattices, a groove and a blind well.

1. Select a registered parent ID in a particular `Topography`. The
   [query](../../topomt/dfnd/feature_depth.py) resolves a unique captured
   `shared_faces` component with the same source key, family, carrier
   support and local regions. A filtered finding is absent from the
   registry. A foreign result, a local-capacity query or a mouth ID
   cannot stand in for this parent.
2. Use the existing crossing counts, including finite seams, and the
   same breadth-first distances as bottom-up. Seed every hull-incident
   region at depth zero. Do one traversal across all openings. This
   avoids the first-passage solve and cumulative cuts. Building the
   incidence scans the graph of the captured result on every call.
   The traversal itself is linear in the selected regions and their
   adjacency. No distance in physical length or time is implied.
3. Return all deepest ties, local region IDs, tetrahedra and rational
   free witnesses. For enclosure return an empty opening map, undefined
   depths and no deepest region. For each physical opening retain the
   patch and incident region IDs, mapped source atom indices and the
   registered mouth ID when present. A pocket or channel needs complete
   reciprocal mouth support even after renaming. A percolating feature
   can have openings and no mouth children. Preserve result identity,
   probe, frame if available and source and calculation attribution.
4. Check these against [the registry](../../tests/test_feature_depth_profile.py),
   including alternate session units, removal and support mutation.
   The deepest regions are observations on this mesh. They are not
   automatically separate cores, summits or subpockets.

| Control | Evidence in the original query | Reading the result |
| --- | --- | --- |
| Tetrahedron, 1.2 then 1.4 Å | Same single carrier, four then zero openings | `Percolating` at depth 0 then `Void` at undefined depth. Neither registers a mouth. |
| Opened and closed shells, 1.4 Å | One versus zero openings | The open pocket has four regions at depth 8. The closed void has no external reference. |
| Two shells with a gap, 1.4 and 2.2 Å | Three components and one opening | Only the intervening pocket has a mouth. Its 200 regions include four at depth 9. No depth leaks into either void. |
| Shallow blind well at 2.2 Å | Two components with distinct openings | Two pockets with separate mouth ownership and different deepest sets. |
| Groove and paired cubes | The independent validator checks openings and connectivity | Mesh depths do not distinguish enclosure by shape. The 49 openings in each cube remain accessible through their parent even though mouth registration differs. |

## What the three passage controls tested

[Protocol](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/section_roles_protocol.md)
frozen in `4dada1a`. [Results and replay notebook](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/section_roles.md).
Reuse the [plane measurement](transverse_apertures.md). The
[runner](../../devtools/benchlab/section_roles.py) authenticates the
models and checks the whole axis analytically against every sphere.
The reference radius at each positive layer follows from the nearest
cardinal wall atom. Check that other layers do not reach this plane
and that off-axis obstacles cannot cut the disk. Independent rectangular
subdivision at depth 10 bounds the total free area in each of 132 planes.
The partition into individual patches still depends on the shared planar
solver. Both registered secant scales gave the same axial normal.

The uniform tube has no window, yet an endpoint-preserving shift makes
both ends appear narrowest. The taper selects the exterior opening.
In the paired extended chambers the registered window stays at 5 Å
and the mouth at 10 Å. The distal edit changes the 7.5 Å layer area
from 0.41165 to 0.09994 Å². Both shifted grids bracket that layer with
two candidates. Identical seven-hop maxima in these two chambers do
not capture that change. The public parent and its four mouth children
remain appropriate. Supplied windows and throats stay experimental.

## Continue beyond channels

**Single-opening review, 14 December 2026, #178 and #180.** At 1.4 Å
the shell, well and groove each have a `Pocket` and a `Mouth`. From
the primary interior station in each, one of six Cartesian rays
reaches the hull directly. Only the shell loses all access while
the probe still fits. Its center admits a radius approaching 4.168 Å
but the last exit closes near 2.01 Å. At 3 Å it belongs to a `Void`.
The well's axis at 6.4 Å loses fit at about 1.683 Å. The two interior
witnesses under its upper hull carry the 1.4 Å parent into two
distinct open parents at 2.2 Å. At the groove midpoint both limits
are about 2.942 Å. [Full comparison and notebook](../../docs/content/benchlab/synthetic/blind_well_d6_r6/escape.md)

For these uniform-radius lattices the [cover](../../devtools/benchlab/escape_cover.py)
excludes trapping for **all** fitting points in either hull at radii
from 1.4 Å upwards. The [endpoint study](../../devtools/benchlab/single_opening.py)
follows original and added interior stations back to each parent,
physical opening and registered mouth. Keep both forms of evidence.
An unresolved cover gives no verdict. A positive clearance gap at a
station establishes confinement there. It does not mark an entire
component as confined.

- **Shape within the open group.** The [spatial measurements](opening_shape.md)
  distinguish the compact well, long open roof and terminal tube exits
  on the three registered controls. At 1.4 Å their volume-weighted
  elongations are 1.03, 4.72 and 32.08. The position of the opening
  area separates the two elongated supports. Preserve the continuous
  measures and local wall evidence while testing deeper, bent and
  partially covered depressions. These examples cannot set a generic
  `Groove` threshold.
- **Enclosure and exposure.** Keep the tetrahedron and two-shell controls
  for zero versus undefined depth. The [paired cube study](lattice_exposure.md)
  matches 49 openings, measures curved walls and certifies directly
  exposed subvolumes despite maximum hop depths of two and eight.
  Separate the public family decision from retaining physical access.
- **Boundary and relief.** Under #179 retain both Y cuts, test disjoint
  volume bins and attribute wall areas to source atoms. Dry banks
  remain available. Convexity needs outward relief on an identified
  surface. An interface needs participants and a localized patch.
  Keep these gates separate from wet connectivity and mouth counts.
  See the [native catalogue](feature_catalog.md) and [support and
  participant gates](../topography_implementation_route.md).

## Reproduce the measurements

Use the existing task directory, one idle-priority CPU, one native
thread, 2 GiB address space and 300 CPU seconds per stage. The script
uses Python. The backend comparison requires the optional
[companion](../../devtools/benchlab/rust_clipping/README.md). The
[archive](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/section_roles_v1.json.gz)
contains the exact models, query and source identities, cuts, grid
membership, extrema, assignments and precision bounds.

```bash
python -m devtools.benchlab.section_roles "$TMPDIR/section_roles_v1.json.gz"
python -m pytest --receptor=llm -q tests/test_section_roles.py tests/test_feature_depth_profile.py tests/test_reading_topography.py
```

Ixtlilton, `MolI_dev@3.14`. The complete four-model replay took 14.39 s
elapsed, 14.09 s user CPU and 172384 KiB peak RSS. The first run and
the replay agreed on every cut, minimum and public summary. Approximate
instrumented CPU times below are sums for these small models. RSS is
the high-water mark of the whole process at the phase calls, including
imports and earlier allocations. No sampling of walks was requested.

| Phase | Calls | CPU s | Process peak KiB |
| --- | ---: | ---: | ---: |
| Strict build and native result | 4 | 1.123 | 171168 |
| Promotion | 4 | 0.017 | 171744 |
| Public depth | 4 | 0.004 | 171744 |
| Locate endpoints | 8 | 0.091 | 172064 |
| Connected sections | 132 | 9.833 | 172064 |
| Area reference | 132 | 0.974 | 172064 |
| Interval minimum selection | 32 | <0.001 | 172064 |

The optional Rust extension was built offline with the lockfile in task
scratch. SHA-256 `133391a0e7cdc518cb1692577344a0afd1761747d01e28f58efcec2960315cb8`.
Python and Rust agreed on raw, public and dry fingerprints and profile
fields excluding attribution on the four corridors, both probes for
the two hollow spheres and six additional groove, well and cube
queries. The latter six backend pairs took 27.03 s elapsed and
359804 KiB peak RSS. The independent receipts check the geometry.
The public distances are checked against graph operations.

### Local qualification

The public query and its reader are in `cf9ec4a`. The four connected
profiles and their replay are in `c06ec7e`. All 208 focused tests passed
in 144.68 s elapsed with 384936 KiB peak RSS, including the prior public
projection audit, original component analyses, registry tests, independent
controls, wet and dry adjacency, attribution and reporting. Ruff,
bounded mypy, both development indexes and single-worker strict Sphinx
with cached offline extensions passed. The two downloads matched their
sources. Replaying the reader from those files alone reproduced the
text and PNG byte for byte. The [normal checkpoint cycle](../forgejo_receiving_2026_11_20.md)
retains full-suite, distribution and platform checks.

### Single-opening follow-up

The protocol is in `3882371`, the clearance cover in `d2db1b6`, the
six-query replay and observations in `d19d3d5` and the reader in `9e31946`.
Run `python -m pytest tests/test_escape_cover.py tests/test_single_opening.py`
to compare against the archive. Each run retains its own attribution.
The test checks method references separately from numerical equality.

On Ixtlilton in `MolI_dev@3.14`, 125 focused tests passed on one CPU
(114.31 s elapsed, 364596 KiB peak RSS), including both strict backends,
the independent controls, public examples, attribution and report checks.
The Rust wheel was built in disposable scratch. Ruff, bounded mypy,
both indexes and strict single-worker Sphinx passed. The downloaded
archive and notebook matched the sources and reproduced all output
including the PNG. Full-suite, distribution and platform qualification
remain separate.
