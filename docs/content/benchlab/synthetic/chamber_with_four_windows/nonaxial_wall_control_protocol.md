# Local wall control for the stepped outlet

Keep the input and aperture candidates of the
[nonaxial admission protocol](nonaxial_admission_protocol.md). In the stepped
outlet, increase the atomic radius at `(1/4, 0, 1/4) nm` from `1/8` to
`9/64 nm`. Its center is above the east window and remains on the hull.
Keep every other atom and route. The expanded radius at the captured probe
is `15/64 nm`. It is smaller than the distance from this atom to the
registered axial leg, so the radius change leaves that leg free.

Apply the same admission and volume checks. The change is local to the
candidate windows. Qualify any change in the extent interval with an independent
volume calculation. Preserve both the original stepped outlet and the wall
control, including their distinct input identities.
