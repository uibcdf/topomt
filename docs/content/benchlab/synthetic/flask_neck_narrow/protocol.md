# Compare the catalog flasks at one probe radius

Use the frozen `flask_neck_narrow.pdb` and `flask_neck_wide.pdb`
argon coordinates with a 1.88 Å radius. Test both at 1.4 Å in
their respective full atomic-center hulls. The catalogue constructs
both with a chamber of nominal radius 9 Å and a neck along positive
y. The nominal neck radii are 2.5 Å and 5 Å.

Locate the origin, the point at y = 12 Å on the neck axis, and the
positive y axis intersection with the verified hull. Check the
straight origin-to-hull segment and its two legs through the neck
anchor. Enumerate the independent components and the openings
reachable from the chamber. Compare the strict Python and Rust
regional graphs and the public chamber feature, including its
mouths. A blocked axis alone leaves open the possibility of a
detour. The checked hull membership determines whether the cavity
actually seals at this probe. Record any departures from the
nominal geometry.
