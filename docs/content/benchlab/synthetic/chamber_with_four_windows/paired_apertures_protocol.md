# Reserve a bent arm with two competing apertures

Use a 0.25 nm lattice with inclusive bounds `[-2,10] × [-2,2] ×
[-1,1]` in lattice units. Number sites lexicographically before
removing vacancies along paths from the origin to `(-2,0,0)`,
`(0,2,0)`, `(0,-2,0)` and the turned outlet via `(9,0,0)` to
`(9,2,0)`. Use a probe radius of `3/32 nm` and default atomic
radius of `1/8 nm`. Give the central caps at `(0,0,±1)` and
the four cardinal atoms around `x = 1/4 nm` radius `1/16 nm`.

Make two copies of a ring sequence along the eastern arm. At
`x = 1/2 nm` and `3/2 nm`, use radius `3/32 nm` for each
cardinal atom. Keep `1/8 nm` at `3/4 nm` and `7/4 nm`. At
`1 nm` and `2 nm`, use radius `19/128 nm`. These paired
neighborhoods provide two candidate boundaries along one
arm. In the matched positive control open the second candidate
slightly by reducing its four radii to `15/128 nm`.

## Fix the ranking and scoring

Apply the [ranked-window rule](ranked_window_protocol.md#prediction)
on the supplied first leg. Freeze the full station profiles and
decisions before checking any cut. In the repeated geometry,
require both candidate stations to be supported and retain them
as alternatives when their area intervals overlap. The matched
control qualifies only if the earlier station is selected while
the widened station still qualifies under the diameter-scale
checks with strictly larger area. This tests the effect of
ranking beyond simply excluding one candidate.

Check the four polylines, the blocked direct chord to the
turned outlet and the distance of the four edited atoms from
the smaller central box. At each of the two registered stations,
keep the other three cut planes and the transverse box bounds at
`±1/4 nm` from the origin. Compare the public partitions in
Python and Rust on the same mesh. Independently verify one
connected center, the four physical window assignments and
volume bounds of width at most `1e-9 nm³`. Require the repeated
geometry to retain a strictly positive central-volume difference.
The volume envelope here concerns the two checked cuts. A width
change alone does not establish that the rest of the arm has
only those possible cuts.
