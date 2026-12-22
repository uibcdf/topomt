# First-departure distributions around finite entry bands

Use the same straight and held-out two-chamber tubes, probes, diffusivity
and five axial launch points as the [tube clock protocol](protocol.md).
Use the same Cartesian all-atom clearance and reflecting walls. The
full tube absorbs at its two axial end planes.

On the straight tube place landmarks at the nine original ring planes
and then repeat with an extra landmark midway between each pair. On
the two-chamber tube use planes spaced by 1/4 nm and repeat at 1/8 nm.
For a given interior landmark define its finite band between the
adjacent landmarks. Absorb locally on the first arrival at either end
of the band. These ends have positive distance from the launch
section. A microscopic recrossing of the launch plane does not stop the
walk. Bind the midpoints of the landmarks to the wet DFN and identify
sections lying on original DFN face patches.

Use three preparations on each launch section. The first gives equal
weight to transverse free lattice sites. The other two condition on
entry from a specified side. Launch uniformly on the neighboring
section and use its first-arrival flux on the target plane, conditional
on getting there before hitting the opposite end of its own band.
Beside a tube cap, use a launch halfway between the cap and the first
interior landmark and stop at either plane. On the reflected lattice,
account for the multiplicities of sites and edges. The entry law is
constructed locally with a uniform upstream preparation each time.

Record the two departure probabilities and the first two moments of
time conditional on the destination. On the central band's two widths,
also record the joint Laplace transforms at D/w² and 4D/w², where w is
the full width of the band. Retain the probability of reaching the
target upstream before conditioning. Check moments against a simple
analytic interval and compare the entry laws on two lattice spacings
of 1/128 and 1/256 nm. If a principal result remains sensitive to the
grid, retain that uncertainty explicitly.

Assemble two renewal models by composing the local kernels. One uses
the same uniform preparation at every visit. The other uses the local
first-arrival law of the incoming side at each visit. At a specified
initial point use a fresh first-passage calculation to the bounding
landmarks or, when on a landmark, to the two adjacent landmarks.
After this first departure use the stated renewal rule. Preserve
point-start conditional times and both absorbing outcomes. The local
laws retain side but reset the transverse position distribution.

Use the previously frozen independent whole-tube reference to score both
models on both tubes, applying the original 10% tolerance in mean time
and 0.05 in exit probability. Matching those scores in this experiment
would validate the axial band model on these supports. The local solves
use the same Cartesian generator as the whole-tube reference. Treat the
comparison as a test of reducing spatial diffusion to landmarks.
An independent clock on arbitrary strict DFN region and face geometry
has its own qualification.
