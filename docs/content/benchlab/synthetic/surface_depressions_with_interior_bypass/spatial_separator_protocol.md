# Infer direction and inclination together

Move the four central sites of the displaced overhang column
to the two registered planes with nonzero yaw and lean. Keep
the hull and atomic radii fixed. Check the two witness columns
have strict probe clearance throughout the height window.
Hold back the plane equations from the search.

Use triples of positive-area wall atoms from the native finite
component to propose exact planes. Group identical equations.
Keep planes that separate the witnesses throughout the window.
For this test require the horizontal cut to reach both transverse
sides of the box for the whole window. Group the co-planar support
and certify that it alone covers the line at the lower limit.

For each surviving plane sweep the full atomic model, including
the contacts with the moving transverse bounds. Verify gap and
basin membership in the full horizontal sections. Require at
least one sampled gap in the shared region of both witnesses.
Retain every verified plane. Record alternatives, footprint
failures and uncertified wall support.

Independently compute the three registered sphere-pair contacts
on each physical plane and the connectivity in the five thin
slabs of the original control. Run the search with positive
controls having pure yaw and pure lean as well as the two mixed
walls. Compare Python and Rust clipping on the SciPy/Qhull mesh.
