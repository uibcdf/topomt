# Local minima and connected volume across a nonaxial chamber window

Use SciPy/Qhull at a fixed probe radius of `3/32 nm`. The near elbow
is the calibration case. The finite periodic tube from the
[two-sided volume study](../chamber_with_staggered_arm_closures/window_sides.md)
is the negative control. Reserve the far elbow with a tighter distal
neck for prediction. Use its existing bend at `3/4 nm` and keep its
outer hull, cap atoms, vacancies and other arms. Enlarge the four
cardinal wall atoms at coordinate `x = 1/2 nm` from `1/8 nm`
to `19/128 nm`. The original chamber box ends at `x = 1/4 nm`.
The four changed expanded balls have radius `31/128 nm`, below
their axial distance of `1/4 nm` to the box. The independent
checker must confirm that the box stays physically identical.

## Select a station using the first leg

Use only the atoms, probe, and the start and end of the supplied
first straight leg. Sample stations every `1/16 nm` from the
start wherever both side boxes fit at both lengths. Use the existing
square sleeve of width `1/4 nm` and lengths of half a probe
radius and one probe radius. The periodic tube uses its full axis.
At each station and length, require both conditions using bounded
areas and volumes.

- The section area is strictly below the area at both ends of the
  two-sided sleeve. A local constriction has shoulders on both sides.
- The connected volume in the inward box is strictly larger than
  in the outward box of equal size. Use the same witness at the
  station on each side.

A length excludes a station if either required strict inequality is
certifiably false. Overlapping bounds leave that length unresolved.
A station qualifies only if both lengths support both conditions.
Select it only if every other sampled station is excluded. Report
unresolved or multiple compatible stations when this criterion
cannot select uniquely. Also retain the smallest sampled section as
a comparator. Evaluate the same rule at the same scales on the three
controls. The construction labels are used only to score predictions.

## Verify the effect on a registered chamber

Check the supplied center-to-mouth polylines against all expanded
atoms. Check whether the direct chord on the held-out bent arm collides.
Compare the held-out reference box with the unedited far elbow at the
same probe. With the other three cuts fixed, independently verify
the four portal connections and original mouth ownership at both the
registered window and the distal neck. Also verify the selected cut
if it is different. Use the existing joint-partition check and bound
center volumes to `1e-9 nm³`. Report missed and excess volume against
the registered window. Keep any verified alternate extents and their
uncertainties. The reference scored here applies to supplied route
geometry and sampled planes.
