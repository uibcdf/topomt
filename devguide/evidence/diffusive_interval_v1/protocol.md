# Interval control for the diffusive clock

Use one-dimensional diffusion through a strip of unit cross-sectional area
in square nanometers. Assign one cell per interval of an equally spaced
partition. The model volume of each cell is its width times the area. The
conductance is the diffusivity times area divided by center-to-center
distance. At an absorbing endpoint use the half-cell distance. The
reflecting endpoint has zero conductance. Compute the mean first arrival
by solving the backward equations with spatially uniform injection on
the specified starting interval.

| Profile | Length (nm) | Diffusivity (nm²/ns) | Left end | Right end | Uniform starting interval |
| --- | ---: | ---: | --- | --- | --- |
| Primary | 1 | 0.04 | Reflecting | Absorbing | First quarter |
| Diffusivity scaling | 1 | 0.08 | Reflecting | Absorbing | First quarter |
| Held out | 1.5 | 0.04 | Absorbing | Absorbing | Last quarter |

Keep the conductance rule fixed between profiles. The independent
reference is the analytic mean solving (D t''=-1), averaged over the
starting interval. For the primary and held-out profiles, test 8, 16, 32
and 64 cells. Require error to converge at approximately second order
and be below 0.2% at 64 cells. Doubling the diffusivity must halve the
mean on the same grid. No fitted parameter enters this control.

For a local departure control, use the width of a 32-cell partition of the
primary interval, with both cell ends treated as absorbing. Evaluate
starts one eighth, one half and seven eighths of the way across this
cell. Compare the exact exit time, its coefficient of variation and
right-exit probability to the exponential jump law of the finite-volume
cell. Report the entry-position dependence and the observed scale mismatch.

This test concerns an ideal interval. General use on a strict DFN needs
independently justified conductances between its actual wet regions and a
separate prediction of transport times on that geometry.
