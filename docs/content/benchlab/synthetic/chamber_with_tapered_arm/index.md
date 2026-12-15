# A chamber with a tapered east arm

The east window of this four-mouth chamber is 2.5 Å from the center.
Three sections farther along the arm have progressively larger
cardinal wall atoms. Their radii are 1.328125, 1.40625 and 1.484375 Å
at 5, 7.5 and 10 Å from the center. The last section is at the mouth.
The increasing radii narrow the available corridor toward the exit.
All 108 centers and source identities match the long-arm chamber.

The [registered measurement](../chamber_with_short_arm/protocol.md)
compares the mean free areas of the two halves of a terminal sleeve.
It evaluates whether a single area can describe the arm at that scale
before using it to select a chamber window. The
[full comparison](../chamber_with_short_arm/comparison.md) includes
the tapered variant, a short arm and four original controls.

The independent reference and the strict Python DFN agree on the
four-mouth channel at a 0.9375 Å probe. The DFN has 57 local regions
in that component. The chamber window at 2.5 Å is verified at an exact
contact radius of 1.25 Å. Across the terminal segment the two mean
areas are approximately 0.361 and 0.192 Å². Using their average
selects the section at 5 Å. The stability check leaves the chamber
boundary unresolved on each station grid.

The [longitudinal profile](../chamber_with_taper_and_local_neck/index.md)
recovers the window by comparing the first constriction with its
immediate downstream span. It also checks a separate geometry with
local recovery during the overall taper.

[Compare the connected sections](../chamber_with_staggered_arm_closures/section_roles.md)
with a uniform passage and two chambers. The smallest sampled area
in this arm stays at the exterior opening on all four grids.

{download}`Exact tapered-arm model <model_v1.json>` ·
[Inspect both new cases in Jupyter](../chamber_with_short_arm/inspect.ipynb).
