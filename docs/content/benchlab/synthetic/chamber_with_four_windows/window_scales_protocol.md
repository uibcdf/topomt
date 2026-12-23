# Reserve two bent arms for a multiscale window test

The [paired-aperture study](paired_apertures.md) supplies the
development cases. Compare the connected volumes inward and outward
in equal square sleeves of width `1/4 nm` and lengths of half,
one and two probe diameters. Use the supplied first leg oriented
from the core toward the exit. A sleeve extending past either
end of that leg is censored. Record any other sampled strict
section-area minimum reached by a complete sleeve. A signed
contrast on such a sleeve describes the combined neighborhood.

## Freeze the rule

Keep the section minimum check at half a probe radius and one
probe radius on both sides. Retain the half-diameter contrast as
a diagnostic. Require strictly positive contrast at one and two
diameters to support a section. A certified nonpositive contrast,
or identical canonical atom-and-box models on both sides at a
required scale, excludes the station. Overlapping volume bounds
without such an identity leave it unresolved. Complete sleeves
can contribute to the ranking even when they reach a second
minimum. Use the existing interval dominance in section area to
choose among the compatible stations. A censored or otherwise
unresolved competitor with smaller or overlapping area can still
prevent a unique selection.

## Reserve the transfer geometries

Use a 0.25 nm lattice with inclusive bounds `[-2,12] × [-2,2] ×
[-1,1]` in lattice units and a `3/32 nm` probe. Number sites
lexicographically before removing axial vacancies from the
origin to `(-2,0,0)`, `(0,2,0)`, `(0,-2,0)` and
`(11,0,0) → (11,2,0)`. The default atomic radius is
`1/8 nm`. Set the two central caps and the cardinal ring at
`x = 1/4 nm` to `1/16 nm`. Use radius `3/32 nm` on the ring
at `x = 3/4 nm` and `19/128 nm` on the ring at `x = 5/4 nm`.
The regular ring at `x = 1 nm` is the construction window.

In the paired control repeat this last three-ring pattern one
nanometer farther along the leg. The additional regular aperture
is at `x = 2 nm`. Keep the probe and all remaining atoms fixed.
The single-window prediction must select `1 nm`. The repeated
control must retain the equal-area windows at `1 nm` and
`2 nm` and abstain. Freeze both predictions before checking
the construction labels.

Verify the four mouth paths, the blocked direct chord to the bent
outlet and the two cuts for the applicable control. Compare the
construction window and the competing distal neck at `5/4 nm`
in the single control. Compare the two regular windows in the
repeated control. Keep the remaining bounds of the chamber box
at `±1/4 nm`. Verify the public assignments and use the
independent all-atom reference for connected volume bounds of
width at most `1e-9 nm³`. Compare both native backends on the
same mesh.
