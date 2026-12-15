# What changes at the last traversable radius?

The [first DFN study](dfn_protocol.md) identifies a winding component
at 0.53 Å. Five chords in its first graph cycle collide. A preliminary
filter on the archived graph still found a physical loop when all
blocked chords were removed. Test that route on the current graph,
retain it before and after shortening and recheck full segments.
Use this filter only to propose a curve. It can disconnect a graph
when no true disconnection occurred.

The [geometric study](circuit_protocol.md) placed the winding limit
near 1.02905858 Å. The selected loop passes a segment check immediately
below and fails immediately above. Before running DFND at those radii,
choose the adjacent binary64 nm values on opposite sides by comparing
exact squared distances. Expect one enclosed component on each side
and a winding change without a change of family. Test this prediction
independently of the graph rank. Pass the probes in explicit nm and
check that both Python and Rust received exactly those values.

Use the same specified axis, atoms, strict hull, search and resource
limits as before. Compare all components, all openings, the public
families and the winding evidence. If a carrier meets the axis, retain
the earlier qualification. Compare native region and face patch
incidences using atom supports, keeping the physical route separate.
At the lower radius trace the selected geometric circuit. A difference
in physical conclusions requires discussion before modifying DFND.
