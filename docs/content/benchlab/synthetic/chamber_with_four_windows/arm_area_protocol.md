# Test the direction and scale of a change in section area

Use the [two staggered arms](staggered_window_protocol.md), their
original source IDs and the captured probe radius of 3/32 nm. On
each arm follow its first straight leg from the core towards the bend.
Keep all four alternative east cuts, the other three arm cuts and the
original references for common, possible and disputed chamber volume.

## Predictions before the new sections

Measure the connected patch containing the axis point on each plane
perpendicular to x. For a candidate at x, compare the areas at x − h,
x and x + h. Use h = 1/64 nm and 1/32 nm at all four candidates. At
the midpoint also use h = 1/4 nm to reach the two neighboring windows.

| Candidate x (nm) | Expected at both short steps |
| ---: | --- |
| 1/2 | Smaller than both neighbors |
| 39/32 | Decreasing toward the bend |
| 5/4 | Smaller than both neighbors |
| 41/32 | Increasing toward the bend |

The far ring edit should leave these local measurements unchanged.
At 5/4 nm with the longest step expect a continuing decrease in the
contracting arm and a central minimum in the reopening arm. Compare
the long-step result with all three earlier search offsets. A result
on three planes describes only those stations. It cannot assert
monotonicity everywhere in between.

Compute both signed changes with interval subtraction. Require a
strict sign for each change. If a difference contains zero, report
the unresolved comparison. Retain the two bounds, even when only one
sign can be established. Reversing travel must swap and negate the
two differences. Minima and maxima must keep their meaning. Flipping
the normal at a fixed station must preserve the physical area and
outlet assignments.

## Check physical support and ownership

Freeze the reference areas before reading DFND areas. Use only the
source spheres, the center hull and the probe. Verify that four disks
bound a single connected patch around the axis, every other expanded
atom clears that patch, and it cannot escape the 1/4 nm square of
the earlier area search. Integrate the exposed arcs independently
of the mesh. Reject a failed geometric assumption. Recheck the
enclosures with the earlier square subdivision.

At each distinct station, require overlap with the selected DFND
portal and interval width at most 1e-12 nm². Check that blocking it
isolates the turned outlet from the other three on the original
Channel. Retain separate tests for a plane with two disconnected
patches and for a bypass. Verify the wet and dry graphs and registered
features before and after the reads, using SciPy/Qhull and both strict
backends. Recheck the four earlier public extents against the saved
all-atom volumes. A directional measurement has no authority to
choose a chamber cut or change a topographic feature.
