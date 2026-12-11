# Do four arms delimit one chamber at the same probe radius?

Use the wide-window model as a parent. Widen the inner north
plane by shrinking its two vertical caps to 1/16 nm. Extend the
north arm by one lattice collar, copying the old hull layer's
centers and radii along the north axis. Keep all four registered
window planes fixed except the north window, which is now at the
previous hull plane. The north inner plane stays within the
chamber. Check the four reference windows in the clipped chamber
and the four mouths in the full hull at the initial probe.

Find candidate constrictions independently of the window labels,
using the aligned station refinement from the closure-order study.
Place fixed axial span witnesses between successive candidate
intervals and after the last candidate in each arm. At each cut
check whole transverse plane coverage and the center component
of the strict Python DFN. Apply the same center-side blocking
criterion as in the radius-cut study. Check the hull topology
independently before scoring the native assignments. Use the
six saved east-arm results as the single-arm controls.

Use cuts at 1.26953125 Å, 1.318359375 Å and 1.337890625 Å.
The middle cut tests an interval statement. On the east side,
check whether a strict straight path still reaches a span beyond
the true window. On the north side, check whether a plane inside
the chamber is already fully covered. Both predicates are exact.
If both hold at the same radius, monotonicity rules out any probe
radius for which the center connects to the north interior span
while being separated from the east exterior span. This tests a
common level set of center connectivity, rather than a claim
about every possible delineation rule.

Independently measure the free volume of each of the two fixed
sleeves containing those span witnesses, with half-width 1.25 Å
in both transverse dimensions. Use the first cut for the east
sleeve and the last cut for the north sleeve. In the full hull
check attachment of the witness to the center at the same cut.
Retain the volume of the specific clipped component containing
the witness. A connection inside the clip remains valid in the
hull. Preserve all unresolved observations and disagreements.
