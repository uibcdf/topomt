# Reserve a window supported by two atom planes

Take both arms in the [contraction experiment](window_transition_protocol.md)
with lattice spacing `H = 1/4 nm` and probe radius `3/32 nm`. Move
only the four cardinal atoms in the ordinary ring at `c = 5/4 nm`.
Move the two at `y = ±H` inward by `H/8` along the first leg and the
two at `z = ±H` outward by the same amount. Retain all radii, source
indices, hull vertices and paths. The opening is now bounded by four
noncoplanar centers. The construction box still ends at `c`, midway
between the two pairs. Keep the remaining five box planes fixed.

## Separate the observables

Use the free area for probe centers in the same square of side `H`.
Record the arm direction from core to bend, the probe, section size,
candidate intervals and bounds for the neighboring minima. A decreasing
sequence needs three ordered interior minima in successive search
intervals with strictly separated area bounds. An overlapping area
comparison or uncertain ordering cannot establish a decrease. Preserve
both unresolved and disproven cases. This is a directional area
measurement. Keep the earlier volume test out of this measurement.

Freeze the three [interval searches](window_localization_protocol.md)
on each arm before using the reference. For each run compare the
minimum near the moved ring with the analytic section geometry.
Check containment of `c` and whether the location enclosure separates
it from both atom planes. A bound too wide to decide remains
unresolved. A certified exclusion of the analytic minimum within
its scope requires review. Expect a decrease on the contracting arm
and a reopening on the other arm. Replay the earlier repeated-window
and reopening controls separately.

## Independent reference

Within `H/8` on either side of `c`, verify that the four atoms
alone delimit the square's free patch. In units of `H` their
expanded radius is `7/8`. With `t = (x − c)/H` and `d = 1/8`,
the squared disk radii are `(7/8)² − (t + d)²` and
`(7/8)² − (t − d)²`. Check the minimum of the free area from the
exposed disk arcs, independently of the sampled positions. Compare
it with the two minima of the clearance along the supplied center
line. Neither quantity alone defines the chamber extent.

## Check all four proposed boundaries

Test east cuts at `1/2`, `39/32`, `5/4` and `41/32 nm`. Keep west,
north and south fixed. Require the four free routes, blocked direct
chord and unchanged construction box between the two distal edits.
Compare the joint partitions for both strict backends using the same
SciPy/Qhull mesh. Check the original mouths and central connected
volume at every cut with the independent all-atom reference. Require
agreement in bounds at absolute width at most `1e-9 nm³` and record
the volume gained or lost against the construction cut.

On each captured Channel query the four alternatives together.
Compare individual extents and common, possible and disputed
volumes with the independent check. Preserve competing valid
extents on the parent and verify that the query leaves the capture
unchanged. Keep this experiment in BenchLab.
