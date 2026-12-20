# Distinguish a constriction from the junction

Keep the displaced junction, probe and hull from the
[unequal-arm control](../unequal_arm_junction/index.md). Enlarge four
atoms in the same transverse layer of its west arm. They sit one
lattice spacing from the vacancy on the two perpendicular axes.
The constriction plane is x = −5 Å. The junction is at x = 2.5 Å.
Use the same atoms, source IDs and centers in both queries.

## Reference

Before inference, verify that the expanded spheres of the four
modified atoms miss the whole central reference voxel and every hull
face with an original opening. Enlargement can reach a closed wall
face and further restrict its free set. The complete centerline of
each arm must remain free. Repeat the independent full-hull component
and opening inventory and the local partition after cutting out
the junction voxel.

Check the whole transverse rectangle at each fixed interior section
in the input. Use exact predicates to bound its free area and certify
the number of in-plane pieces with the independent power-cell
reference. Keep all intervals. The constriction plane must stay
connected and have positive area. Require the changed area interval
to lie below the original interval at that plane. To identify a
minimum among the sampled sections, require the changed interval to
be strictly below all other changed intervals. An inference about a
continuous minimum needs its own bound.

## Predictions and scoring

Replay the terminal-triple and spatial section selectors from the
original unequal junction. Keep both thinning orders and both
section spacings. Run inference from the modified steric model
without the construction point, evaluation box, throat location
or named openings. Bind the comparison to the original saved
observations and save the new predictions before scoring.

Use the same 2.5 Å mean-point and 4 Å witness tolerances. Compare
each cut to the same reference voxel using its missed and excess
volumes. Preserve every valid cap assignment and any abstention.
After matching opening IDs by the fixed reference anchors, report
the signed displacement of the predicted plane for each arm, and
the actual distance of the west plane from the altered layer.

Interpret a change in section area, a change in the graph separator,
and a change in the position of a spatial cap as distinct outcomes.
Test both Python and Rust on the same strict queries. Run one process
and numerical thread at a time on one idle-priority CPU. Use at most
4 GiB address space, 120 CPU seconds and 135 seconds elapsed per stage.
