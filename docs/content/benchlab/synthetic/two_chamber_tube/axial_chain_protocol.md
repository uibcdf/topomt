# Two rooms without a mouth

Freeze this test of serial chamber measurements on a captured Channel
before evaluating either solver. It belongs to
[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179) and
[#38](https://git.uibcdf.org/MolI/topomt/issues/38).

## Geometry

Use units of 1/256 nm throughout. Place four atoms at each station, at
`(x, ±48, ±64)`, in increasing lexicographic order. Number them from
zero. The five pairs of station and radius are
`(−112, 38), (−64, 39), (−16, 40), (48, 40), (112, 38)`.
Use the hull of the centers, a probe of radius 39 and strict clearance.
Keep every atom when restricting the domain to the interval between
two stations.

The corner distance from the axis at each station is 80. All other
rings leave slack at its axial limit. Every transverse section admits
a path to the axis from any free point by radial contraction. On the
lateral faces the squared distance to some site is at most
`64² + 32² < (38 + 39)²`. Only the ends can open to the exterior.

## Predictions and checks

* At capture there is one connected parent with two exterior openings.
  The three interior sections in axial order close at 41, 40 and 40.
  At 40 the two equal sections close together. At 41 the remaining
  interior section closes. All four interval midpoints remain free at
  both radii. Expect three and four components respectively.
* At capture check all four slab volumes by the independent all-atom
  checker to 10⁻⁹ nm³ absolute width. Check the three positive portal
  areas by integrating the four corner disks at each station. Require
  overlapping bounds, with area width at most 10⁻⁹ nm².
* Cut all three sections jointly. In order, expect exterior incidence
  counts of 1, 0, 0, 1 and internal incidence counts of 1, 2, 2, 1.
  The two middle rooms meet across a common portal on opposite sides.
  The third room has two simultaneous first joins. Preserve both.
  Require one distinct capacity core in each connected room.
* Compare both strict backends. Repeat after reversing input order,
  keeping the source IDs. Check the measured geometry and incidence
  independently of local numbering. Check the sum by original wet
  region and over the whole channel. Verify the unchanged registry,
  graph and existing two-child contract.

Use the earlier [rectangular controls](rectangular_throats_protocol.md)
and the original buried split to check transfer. These are measurements
on the parent. Any change in feature registration needs separate review.
