# Prospectively test a diameter-scale chamber window

Reserve a matched pair with a longer bent eastern arm. Use
`3/32 nm` for the probe and a lattice spacing of `1/4 nm`.
Number the complete box of lattice sites lexicographically before
removing its vacancies. The box has half-lengths `(5, 2, 1)`
in lattice units. Keep the west, north and south paths from the
origin to their hull faces. The east path follows
`(0,0,0) → (4,0,0) → (4,2,0)`.
The two central caps remain at `(0,0,±1)` with radius `1/16 nm`.
Shrink the four cardinal wall atoms around `x = 1/4 nm` to
`1/16 nm`. The moved reference window is at `x = 1/2 nm`.
The other three reference windows and the two transverse bounds
of the central box remain at `1/4 nm` from the origin.

In the matched variant enlarge only the four cardinal wall atoms
around `x = 3/4 nm` from `1/8 nm` to `19/128 nm`. The
expanded radius `31/128 nm` is below their distance of
`1/4 nm` to the moved reference box. Verify this directly.
Include the [uniform tube](nonaxial_window_selection.md#looking-farther-along-the-arm)
as a negative control. The model construction, probe and sizes
are fixed before scoring.

## Freeze the window decisions

Give the selector the atomic model, probe and endpoints of the
supplied first straight leg. Sample every `1/16 nm` from the
start wherever one probe diameter fits on each side. Use the
axis point as the common free witness and the existing square
sleeve of width `1/4 nm`.

At each station, measure the accessible section area and check
its shoulders at half a probe radius and one probe radius on
both sides. Require a strict local minimum at both scales.
Measure the connected volume toward the chamber and toward the
mouth in two boxes of length one probe diameter. Require a
strictly positive lower bound on inward minus outward volume.
A required inequality that is certifiably false excludes that
station. Bounds that overlap the comparison preserve uncertainty.
Select only a supported station whose competitors are all
excluded. Retain compatible alternatives and the minimum-area
comparator. Score the recorded predictions only after this step.

## Independently score the two chambers

Verify all four center-to-mouth polylines, the collision of the
direct east chord and the unchanged reference box across the
pair. With the other walls fixed, verify the cuts at the moved
window and distal ring. Check any selected plane if it differs.
Use the joint-partition comparison in Python and Rust and the
independent all-atom reference. Require one connected central
part, four distinct original mouth assignments and a bounded
central volume of width at most `1e-9 nm³`. Report captured,
missed and excess volume relative to the reference box.

The selection succeeds on this panel if it locates the moved
window in both variants with the required incidences and
abstains on the uniform tube. Record failure or ambiguity where
the evidence requires it. Qualify any successful prediction
at the supplied probe, route and sampled stations.
