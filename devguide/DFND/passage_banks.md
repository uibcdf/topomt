# Dry adjacency and local escape in the tube and groove

**15 December 2026, [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The [protocol](../../docs/content/benchlab/synthetic/surface_groove/passage_protocol.md)
in `0b6a3d3` compares face with edge adjacency and asks separately
about detours and enclosure.

## Additional geometric check prompted by the grouping result

The primary comparison found nine dry components in the groove by
face and one by edge at both radii. At 1.4 Å, 386 additional pairs
span different face components. This suggests a test for a possible
triangulation effect before interpreting line contact as a wall.
Keep the two native policies unchanged. On the same full-dimensional
cells use the existing common subdivision for coplanar faces of
opposite orientation. Link dry cells across a seam only if the
intersection has positive area. Compare these groups with both native
partitions. Check two pyramids with matched and crossed diagonals and
retain the individual contact triangles and their overlap polygons.
This diagnostic can distinguish a missing common triangle from true
edge-only contact. It cannot establish lateral confinement.

## Results and decision

[BenchLab study](../../docs/content/benchlab/synthetic/surface_groove/passage_banks.md)
· [notebook](../../docs/content/benchlab/synthetic/surface_groove/inspect_passage.ipynb)
· [graph audit](../../devtools/benchlab/passage_banks.py)
· [lateral test](../../devtools/benchlab/lateral_barrier.py)
· [replay tests](../../tests/test_passage_banks.py).

All four queries have one wet parent. Rebuilding the two native
partitions from the same source quadruplets reproduces every dry
membership. Comparing the strict region graphs after removing only
the query-dependent component and external link keys preserves the
wet geometry, including the opening patches. The public results here
are from the original face query.

| Case | Probe (Å) | Nodes | Face links | Additional pairs by edge | Across face components | Planar overlaps | Overlaps across components |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Tube | 1.2 | 388 | 715 | 2626 | 0 | 0 | 0 |
| Tube | 1.4 | 402 | 746 | 2786 | 0 | 0 | 0 |
| Groove | 1.4 | 675 | 934 | 3261 | 386 | 395 | 164 |
| Groove | 2.2 | 704 | 989 | 3534 | 393 | 421 | 164 |

**One component can be recovered without admitting line contacts.**
In each groove query, the nine face components connect through
positive-area overlaps between twelve pairs of components. Edge
adjacency also connects a thirteenth pair directly, `DRY-8` and
`DRY-9`. They share an edge with no common area. These IDs are local
to each query. A small dry volume can be continuous with a larger
one. At 2.2 Å each of the four six-node groups occupies 0.60535
probe volumes and shares a surface with the largest group.

The [common subdivision](../../topomt/dfnd/core/mesh_seams.py)
uses exact planar intersections of oppositely oriented faces in the
full nonflat mesh. Select a polygon only when both owners are dry.
We reuse the DFND geometric operator here. Controls with crossed
and matching diagonals check an analytic square. A separate
octahedron with two opposite quarters marked dry tests pure line
contact. These controls test incidence on supplied cells and carry
no claim about probe fit. Agreement of the area and edge partitions
on the tube and groove need not generalize.

**A detour and confinement coexist.** In the tube at 1.4 Å six
of the 21 station chords are obstructed with a certified free
alternative along the given path. The off-axis chord joining the
first and last stations stays free. All 21 are clear at 1.2 Å.
The four long sides of the internal prism are covered at both radii
(122 and 143 triangular leaves at 1.4 and 1.2 Å). All 31 hull facets
meeting the band also pass. For the groove, continuous upward strips
span the same 11 Å with full widths of at least 2 and 1 Å at 1.4
and 2.2 Å. The 84 transverse ray samples per query are diagnostics.
The continuous tests support the barrier and exit conclusions.

All 81 tube atoms and all 240 groove atoms occur in dry quadruplets
at the two respective radii. Restricting coverage to these atoms thus
leaves the original test unchanged. This also accounts for all first
wall hits (84 per tube query, 49 per groove query). Atom membership
cannot localize the contact. The dry share of physical exclusion
ranges from 52.96% to 85.33%. Strict and closed overlap of expanded
balls both give one excluded group in each profile, using the
[convex-hull argument](dry_banks.md#additional-control-after-measuring-the-dry-fraction).

**Open decision under #180.** Keep `face` as the reproducible
default and `edge` as a sensitivity check. Review a separate
positive-area contact relation with the maintainer before adding
a native policy or changing any component, depth or family.
Retain the original triangles and polygon of each overlap. Test
subdivision invariance on a second mesh with the same physical
support and require a true line-only control. In spatial step 4,
measure which part of the wall faces each wet region over each
station interval. Leave the remainder of the path unclassified.
The test prism is a sufficient barrier on this support. Its sides
do not locate the physical contact surface or the best axis.

## Reproduction and archive layout

The primary protocol in `0b6a3d3` and the additional check in
`cccb0c2` precede their respective measurements. The implementation
and four archives are in `d71eade`, the line-only control in
`25c1a96` and the reader in `acda2c7`. Run from the checkout with
a fresh disposable directory in `T`, one worker and single-threaded
numerical libraries. Each command expects an unused output name.

```bash
python -m devtools.benchlab.passage_banks straight_tube_narrow_dense 1.2 "$T/tube12.json.gz"
python -m devtools.benchlab.passage_banks straight_tube_narrow_dense 1.4 "$T/tube14.json.gz"
python -m devtools.benchlab.passage_banks surface_groove 1.4 "$T/groove14.json.gz"
python -m devtools.benchlab.passage_banks surface_groove 2.2 "$T/groove22.json.gz"
python -m pytest tests/test_passage_banks.py tests/test_dry_banks.py tests/test_dfnd_wet_dry_adjacency.py
```

The tests and notebook pin all four SHA-256 digests. Each input
pins the earlier opening survey, including its free moments and
public query. The tube reader differs by one binary64 step in atom
radius from the initial validator model. Both pass the original
route. The new measurements use the reader's model. The chord
blocker list is checked against the validator segment predicate.

- `graph.tets` orders the dry nodes by four source IDs. All links,
  groups and coverage trees index that array. The native `dry_edges`
  retain nonpermeable face records under either rule. The archive
  enumerates all distinct face pairs and the additional edge pairs
  separately. Native grouping needs only enough links to connect
  each shared-atom bucket. A seam records both source triples and
  its polygon in nm. Some overlaps can in principle lack even a
  shared edge. Test area on the entire mesh.
- Check [dry coverage](dry_banks.md#reproduction-and-checks) in
  node order. The 2169 dry occurrences pass with 2790, 2698, 2923
  and 2660 visited pieces in table order. Whole-mesh moments minus
  bounded free moments give the full excluded moments. Check mesh
  volume against the reference hull. Keep each bank's volume and
  principal lengths separate from the global measurements.
- For each signed prism side, order its corners in transverse
  coordinate and axial height as low-low, high-low, high-high,
  low-high. Split along the first-to-third diagonal. Each entry
  records a child path and the source ID covering all vertices
  of the resulting triangle. Digits 0 through 3 refer to the
  [four midpoint children](../../devtools/reference_validator/verify/boundary_volume.py).
  Convexity covers the whole leaf. A gap or unresolved subdivision
  alone establishes no free exit. Strip widths are **half** widths
  in nm in the archives.

The Python measurements reused the saved bounded wet integrals.
Elapsed seconds and peak RSS in KiB on Ixtlilton in `MolI_dev@3.14`
were 11.84 / 299512, 12.36 / 299036, 14.52 / 306456 and
13.51 / 306128 in table order. Each ran separately on one idle-priority
CPU with limits of 300 CPU seconds and 2 GiB address space. These are
study costs including startup and verification.

## Delivery checks

The 37 geometry and adjacency tests passed with both strict backends
available, followed by the additional octahedron control. Another 71
local-exit, reader, reporting, documentation and attribution tests
passed. The Rust extension was built offline in disposable scratch.
Ruff, bounded mypy, both offline indexes and the strict single-worker
HTML build passed. Replaying the notebook and archives from the built
site in isolation reproduced its text and figure byte for byte.
Only the new notebook was executed for this reader check. The
[regular checkpoint](../forgejo_receiving_2026_11_20.md) retains
full-suite, package and platform validation. No native graph rule
or public catalogue change. Both plan counts stay unchanged.
