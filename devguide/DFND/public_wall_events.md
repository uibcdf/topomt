# Locate wall events on a supplied separator

**21 December 2026 · [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)
and [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**

`get_feature_wall_events` starts from a registered wet feature and
two parallel layers with corresponding basin anchors. Each anchor
track requires exact strict clearance along a line inside the hull.
Every named separator has its own event schedule and section samples.
Use the [layer passage evaluation](public_layer_passage.md) for
connectivity inside a capped volume.

## Geometry and evidence

Intersect the finite atomic-center hull with the separator. Restrict
each sphere of radius atom radius plus probe radius to the same
plane. Its projected center is at the foot of the perpendicular and
its in-plane squared radius is the squared expanded radius minus
the squared perpendicular distance. Exact bounds on the height
window and chord direction exclude spheres outside this support.

Enumerate the critical contacts of the exposed disk arrangement and
polygon. These are the polygon vertices, disk extrema along the
sweep, pairwise circle intersections and circle–edge intersections.
A point has rational coordinates plus a rational vector times a
single square root. Power and hull signs at that point reduce to
the sign of a rational number plus a rational multiple of the root.
An exact squared comparison resolves signs of opposite terms.
Discard circle contacts hidden in other spheres. A covered polygon
vertex still describes a change of the hull footprint and carries
`occluded=true`.

For an exposed interior contact with two limiting spheres, opposite
transverse derivatives give the two sides of a pinching gap. The
ordering of their transverse slopes as the height increases
determines opening or closure when the linear contact is
nondegenerate. Keep the exact limiting source indices. Other
contacts retain their geometry and the neighboring samples.

Compare rational and quadratic heights by exact identity to group
ties. Use outward rational square-root bounds to order distinct
events. A group with overlapping enclosures of distinct heights
has unresolved order. Contacts exactly at either window edge
have separate entries. A rational interior sample on either side
of a bracket records the strict section groups and all separator
gaps. A reachable gap witness can be traced to the matching wet
regions of the parent. The full section may have other events away
from the separator. Basin passage is verified at the reported
samples. Geometric events on the separator have their own proof.

## BenchLab qualification

| Control | Public result and independent reference |
| --- | --- |
| [Raised wall](raised_wall_pass.md) | The northern and southern gaps open at 2.948523101 and 3.074505878 Å. Their Cartesian enclosures intersect the independent circle solutions. The limiting pairs are `[6, 7]` and `[5, 6]`. The first adjacent open sample connects both basin anchors, and its DFN gap witness has positive local wall area from both limiting atoms. |
| [Two inclined walls](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/inclined_overhang.md) | On the gentler wall, the independent northern reclosure and reopening at 2.984914543 and 3.042000492 Å both involve atoms `[7, 17]`. The adjacent basin samples separate and reconnect respectively. The steeper control retains its distinct schedule. |
| [Paired and staggered overhangs](oblique_separator.md#staggered-openings-and-a-path-that-changes-height) | Retain both named separators. The paired geometry gives equal transition heights with different source atom pairs. The staggered geometry gives separate schedules and retains the two west wall contacts at exactly 3.125 Å. |
| [Symmetric wall](surface_wall_sweep.md) | Two openings at the same algebraic height have one level with two spatial contacts. Both positions and the squared height match the independent equal-radius formula. |
| [Changing footprint](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/switching_footprint.md) | The supplied yawed and inclined plane reaches the independent hull corner at exactly 3.125 Å. Its point is covered. The retained footprint transition is distinct from local gap events. |

The [regression panel](../../tests/test_feature_wall_events.py) includes
a rational window-edge test and a blocked anchor track. The
[reader example](../../docs/content/user/reading_topography.md#where-does-a-gap-open-or-close-on-a-wall)
is executable on the raised-wall control.

Six sweep comparisons on Ixtlilton used one worker and one numerical
thread in `MolI_dev@3.14`, with SciPy/Qhull and each strict clipping
backend. The outputs agree after excluding the attribution envelopes.
Mesh, wet and dry keys and public registry records also agree.
The isolated Rust companion has SHA-256
`9b250c00b309b999c4c84cae6e409c9fcfd4875c00614ff8859fcc54676f1069`.

| Case | Atoms | Interior levels across separators | Python / Rust query (ms) |
| --- | ---: | ---: | ---: |
| Raised | 17 | 2 | 36.7 / 30.2 |
| Inclined, gentler | 18 | 7 | 95.9 / 87.3 |
| Inclined, steeper | 18 | 5 | 77.7 / 82.0 |
| Paired | 18 | 12 | 164.1 / 147.0 |
| Staggered | 18 | 11 | 177.2 / 156.9 |
| Changing footprint | 11 | 6 | 47.6 / 44.5 |

Times are medians of three calls on each already captured result.
Peak RSS for the process, including imports, capture and both queries,
was 182,868 KiB. The work scales with the number of circles meeting
the separator and window. It runs on demand.

In an additional raised-wall trial, SciPy/Qhull had 26 tetrahedra
and the installed experimental T-Rux provider had 24 with symbolic
ties. Both returned the same physical events and sampled incidence
after excluding mesh-local gap region IDs. This test used the
existing `0.1.0` editable. [Provider details](trux_opt_in_2pk4_2026_12_21.md#face-label-restoration-and-a-wall-event-control).

## Verification

The focused run passed 70 tests. Ruff, targeted mypy and both
developer-guide indexes passed. A wheel from
`db840fd317fc7efd08ec5f3358f41219776bf6ee` passed the 15 selected
tests for the wall-event query and reader with both clipping
backends available. The installed modules match the checkout bytes.
The wheel SHA-256 is
`b66256cc369f1dbed2d78148db36e2256d9b3d7a3c00ddc6e248c4e7f5be1b04`.
Versioningit 2.3.0 was used from the existing auxiliary development
environment. The isolated build generated `topomt/_version.py`
and marked the version with `.dirty`. Full distribution
qualification retains its separate checkpoint.

The strict serial Sphinx build and the local navigation check
passed on the implementation commit. The check covered 549 HTML
pages and 240,282 local links and found the new wall-events heading.
Notebook execution was disabled for HTML. The reader example passed
in both the source and installed test panels.

## Remaining stage 6 acceptance

The observed wall events qualify within their specified separators
and windows. The [wall inference query](public_wall_separator_inference.md)
adds plane proposals, support for local motifs and readback of
ambiguous alternatives from supplied basin tracks. For a nested
feature, review the spatial extent, identity and relation
independently. Continue the
[catalogue review](taxonomy_architecture_decision.md#evidence-for-the-catalogue-review)
with route-specific confinement and original opening evidence.
