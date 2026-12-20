# Find a wall pass among noncoplanar centers

Start from the frozen asymmetric floor. Raise its atom at the
origin by one quarter of a lattice spacing. Its radius, the probe
radius, the remaining coordinates and the center hull stay fixed.
The floor centers are now noncoplanar. All floor centers are below
the search interval, and the expanded roof spheres are above it.
The free horizontal footprints therefore grow with height in that
interval. The preflight cut of the unchanged input revealed two
small isolated pieces as well as the two depressions. Select the
two pieces with greatest area from the lower section. Require
their area intervals to separate them from every other piece.

## Independent predictions

Every route between the two sides of the floor crosses $x=0$.
On that plane the three middle-column spheres give circles with
equal expanded radius $R=5/4$ spacings. Consider one side of the
raised sphere. Write $u=|y|$, let $w$ be the gap to the next row,
and let $h=1/4$ be the rise. At the pass the two circle boundaries
satisfy $u^2+(z-h)^2=R^2$ and $(u-w)^2+z^2=R^2$.
Subtraction gives $2wu=w^2-h^2+2hz$. The larger root of the
substituted quadratic is the height of the pass. Require the
point to lie between the two projected centers and above their
heights. The northern gap is $5/4$ and the southern gap is $1$.
The first pass uses the northern circles.

For $0\le z\le h$ even the smaller horizontal half-width of each
circle on this column is at least $\sqrt{R^2-h^2}$. All three
intervals overlap there. Above $h$ they shrink monotonically.
The whole dividing plane below the first pass is covered. Between
the two pass heights one aperture is free, and a second aperture
appears above the southern pass. Independently check the three
registered caps with exact power cells and two fixed points on the
chosen sides. The aperture counts are zero, one and two.

## Native prediction

Give the predictor the captured atomic wall, the height direction,
the rectangular footprint and the search interval. Use connected
horizontal sections of the full expanded-atom geometry. Bisect
the height of the first connection between the two lower-cut
pieces. Keep a strictly classified lower and upper bracket.

Search exposed pair seams for a height maximum in this bracket.
Require the candidate to lie in the footprint and above both
centers. At the two bracket endpoints, test a short horizontal
segment perpendicular to the projected line joining the two
centers. Require this segment to connect the two distinct lower
pieces above the threshold and to be obstructed below it. This
binds the pair candidate to the observed first connection.
Use the native finite graph and wall measures to retain the
positive limiting atoms and the checked segment support. Compare
the predicted height and location with the independent circle
formula after completing the prediction. Leave the result
unresolved if the pair support is ambiguous.

Repeat with both DFND clipping backends on the same SciPy/Qhull
mesh. Run serial stages on one idle-priority CPU, one numerical
thread, 4 GiB address space, 120 CPU seconds and 135 seconds
elapsed per stage.
