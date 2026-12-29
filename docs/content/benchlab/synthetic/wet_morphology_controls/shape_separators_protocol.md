# Do neighboring trapped positions still communicate?

This additional prediction follows the [shape and escape protocol](shape_and_escape_protocol.md)
in `169d3557`. It precedes the new radius queries. Use the same two
sources, frozen coordinates and increasing radii.

At 4.58 Å take the four positions on $y=0$, $z=H-d$ with $x/P$
equal to 0.5, 1.5, 2.5 and 3.5. Each lies inside one lattice interval.
Check that each center has strict positive clearance. The banks at
$y=\pm2P$ and all the atoms farther out occupy the full height of
each intervening plane $x/P=1,2,3$. Their covering distance in
the plane is at most $\sqrt{(2P)^2+(P/2)^2}$. Verify that the same
bound covers the entire exterior of the center hull.

Expect four distinct enclosed components represented by four
different `Void` features in each capture at 4.58 Å. Keep any other
components. These four witnesses give a lower bound on their number.
At 1.4 Å all four positions should belong to one `Pocket` with
one `Mouth`. At 4.55 Å all four should have an exit, possibly by
different openings. At 4.625 Å all four positions should be excluded.

As a test of the interval limits, at 4.58 Å move both ways from
each midpoint to points inside and outside its predicted free
interval, at offsets 0.05 and 0.15 Å. Retain strict tests at the
corresponding contact limit in the independent geometry. Require the
interior pair to share the midpoint's component. The interpretation
applies to these fixed cuts of the two systems.
