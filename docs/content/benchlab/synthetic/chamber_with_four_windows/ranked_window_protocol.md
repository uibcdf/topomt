# Reserve an extended bent arm for the ranked window test

Use a 0.25 nm lattice with half-lengths of `(6, 2, 1)` lattice
steps and a probe radius of `3/32 nm`. Number all sites before
removing vacancies along the west path to `(-6,0,0)`, north
and south paths to `(0,±2,0)`, and the eastern path
`(0,0,0) → (5,0,0) → (5,2,0)`. Keep the two central caps
and the four cardinal wall atoms at `x = 1/4 nm` at radius
`1/16 nm`. Use radius `3/32 nm` for the internal ring at
`x = 1/2 nm`. The construction window is the regular ring at
`x = 3/4 nm`. Give the downstream ring at `x = 1 nm` radius
`19/128 nm`. Leave the other wall atoms at `1/8 nm`.
The reference central box ends at the construction window.
Its other bounds are `±1/4 nm` from the origin.

## Prediction

Supply the first straight leg, the input and the probe to the
selector. Apply the [diameter-scale checks](relocated_window_protocol.md#freeze-the-window-decisions)
unchanged at every eligible station. Among the compatible
stations, select a supported section only if its upper area
bound is strictly below every other compatible section's lower
bound. An unresolved smaller competitor or overlapping bounds
leave the question open. Reuse the uniform-tube negative
control. Record the unconditioned minimum area as a comparator.
Freeze all predictions before verifying the construction label.

## Independent score

Check the four center-to-mouth polylines and rule out the
straight chord to the turned outlet. Establish the construction
box independently, including one connected center, four
accessible windows and central volume bounds. Verify the
construction cut, the downstream neck and every compatible
cut at an absolute volume width of `1e-9 nm³`. Compare the
two native backends on the same mesh and determine the missed
or excess volume of each qualified cut. Keep the original
mouth ownership for each part. Score the frozen rule as
successful on this case only if it selects the construction
window and abstains on the uniform tube.
