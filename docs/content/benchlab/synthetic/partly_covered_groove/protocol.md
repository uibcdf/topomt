# Matched trench and partial roof protocol

Use the original 240-atom `surface_groove` PDB and its received uniform
argon radius. Keep every original source atom, the bottom, the walls and
the atomic-center hull. Complete the top lattice at x = −11, −8 and −5 Å
by adding sites at y = −5, −2, 1 and 4 Å on the existing roof plane.
Append the 12 sites in increasing x, then increasing y, in PDB
source order. The same radius applies to all sites.

Check both structures with probe radii of 1.2 and 1.4 Å, using strict shared
faces, SciPy/Qhull and positive-area dry adjacency. The geometric hypotheses
must pass against the atom balls before inspecting DFND:

- All five other hull faces are covered in both structures.
- Filling the upper lattice covers the entire left part of that face
  up to x = −3.5 Å, inclusive. At (−8, −0.5) Å this blocks all vertical
  escape under the roof. For any route from that station to the hull,
  the exit must be more than 4.5 Å away in x.
- The prism x = [−10.5, −3.5], y = [−0.55, −0.45],
  z = [2.98, 3.02] Å admits centers in both models. In the open trench
  all those centers have a direct upward path. In the covered model
  they can go horizontally to x = 4 Å and then up to the exposed roof.
  Verify the entire horizontal and vertical sweeps.

The coverage and free paths are monotone in probe size. Prove the cover
with the smaller radius and prove passage with the larger one to establish
both over the full interval between the cuts. Evaluate the complete upper
face from its original hull rectangle and compare the free area with the
physical DFND openings on 3 Å longitudinal bands and on the same bands
shifted by half a bin. Integrate the two subdivisions of the face using
the same planar primitive.

At the covered station use the exact x coordinate of the original −8 Å
column, the midpoint between the received −2 and 1 Å rows and half the
received roof height. Minimize squared distance to all atoms over the
registered two-segment exit route. If it equals the station's squared
distance to the nearest atom, the detour is available whenever a probe
fits at that station. This checks the fit–escape distinction separately
from vertical exposure and the earlier local-capacity classifier.

For the compatibility comparison, retain the public `local_capacity`
names and the native occlusion, buriedness and elongation of each component
at both radii. The number of graph steps can change when the same floor
acquires a roof. Keep these values with their query policy and compare
them to the route and aperture evidence without changing any threshold.

Follow the covered station, the exposed station and the exposed hull
witness to their public parent and original physical mouth in both clipping
backends. Follow the openings and finite component by witnesses as the
probe changes. Proofs and area records describe the fixed atom-ball
models, the specified prism and the supplied spatial direction. Retain
the public topological families.
