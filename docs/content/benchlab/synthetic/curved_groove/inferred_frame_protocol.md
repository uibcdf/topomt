# Infer a local frame from one opening

Use the two original bent models at 1.4 and 1.6 Å. Use the original
straight groove at 1.4 Å and the uniform matched well at 0.9375 Å as
directional and compact controls. Receive strict shared-face results
from SciPy/Qhull with positive-area dry adjacency and one worker.

The inference receives the molecular geometry, the captured graph
and the physical opening. It does not receive the construction
course, station positions or orientations. For this study admit one
opening supported by a single rectangular Cartesian hull face.
Derive that face and its inward normal from the original boundary
patches. Independently reconstruct the planar power cells on the
whole face. Keep internal edges between two cells where the complete
edge has positive clearance. Endpoints alone are insufficient.

Use a longest ordinary shortest path of the retained graph as the
candidate course. The distance is along this finite graph. The
inference leaves disconnected and zero-length graphs unresolved.
Use an end-to-end chord divided by the diameter of a circle of the
same opening area of at least 1.5 as the initial screen. In the trial
the known straight groove fell below it. Record this outcome and
continue measuring any supported candidate so that the screen can
be evaluated against its recovered directions.

Sample the candidate at one fifth, one half and four fifths of its
graph length. Take secants with half windows of one and two probe
radii on that same candidate. Use the perpendicular to the wider
secant in the face plane. Round its circle parameter to a rational
before verifying the two unit rays. Keep the angular difference
between the two scales. Measure depth from the face and local
width at an inward distance of one probe diameter. Leave a station
unresolved if that descent stops early, if the two secants differ
by more than 20 degrees, or if a cross-section lacks opposing
atomic wall hits.

Check every candidate edge against every atom. Locate each accepted
roof station and its interior cross-section in DFND and preserve
their original public parent and physical opening. Independently
compare the finished sections with the supplied construction
course. Report distance to the nearest segment and the angle to
its transverse direction. Use a 20 degree tolerance for this
directional comparison. Treat equality of input roofs and symmetry
of the local frame under normal reversal explicitly.

The original local secants exceed the trial angle at two straight
stations near the path ends. Compare a second construction using a
sub-chord between path vertices. It must span all three station
positions by arclength and be clear against every atom. Each
intervening vertex must be within one probe radius of the closed
chord. Rank qualifying
chords by smallest maximum displacement from the path, then
largest supported span. If one qualifies, use its direction to
measure the same stations and retain the original secants for
comparison. Otherwise keep the local directions.
