# Matched shallow and deep bends

Build a 3.75 Å lattice with x indices −5 to 5, y indices −4 to 6
and z indices 0 to 5. Occupied sites are argon with the same
received radius in both variants. Keep the same atomic-center hull.

The supplied plan has vertices (−3, −2), (0, −2), (3, 2) and (3, 4)
in lattice units. In eligible layers, remove every site whose
horizontal distance to the closed piecewise-linear course is
strictly less than 1.25 lattice spacings. Carve layers 4 and 5
in the shallow groove and layers 1 to 5 in the deep depression.
Use the same atom row order, increasing x, then y, then z among
the sites that remain.

Measure both models at 1.4 and 1.6 Å. Certify the following with the
original atom balls and exact coordinates before receiving DFND:

- Every point within 0.9375 Å horizontally of the full course has
  a free upward path from layer 4 in both variants. In the deep
  variant the same holds from layer 1. The straight endpoint chord
  at layer 4 crosses an occupied site.
- At the midpoint of each segment, derive the two opposing
  horizontal normals from that segment alone. At layer 4 measure
  the distance to the first wall going both ways, and sum the
  distances to obtain the section width. Record the two wall
  owners and the outward distance intervals.
- From the corresponding point on the upper hull, measure the
  vertical distance to first atomic contact. Report depth and
  depth divided by the width at layer 4 separately. The two
  measurements share a specified station and physical frame.
- At each lowest tested station, compare its nearest-atom distance
  with the minimum distance anywhere on its complete vertical
  exit. Equality certifies the same fit and escape limit there for
  the uniform atomic radius. Keep this independent evidence
  alongside the local-capacity occlusion ratio.
- The floor and all side faces are covered at both radii. The
  upper atoms are identical, and the next layer is farther away
  than either expanded radius. Evaluate the common upper face
  from its original rectangle and match its area and both
  longitudinal grids to those of the physical openings.

Use strict shared faces, SciPy/Qhull, positive-area dry adjacency
and one worker. Check the positions at the upper hull, the layer-4
stations and in the deep variant the layer-1 stations. Record
whether they share a public parent and a physical opening.
Compare the Python and Rust graph and boundary support.

The supplied course is a control with two turns. Its frame is
known from construction. The depth and width observations leave
the automatic inference of directions and a morphology threshold
for independent qualification.
