# Can the strict DFN predict time to a tube exit?

We compared two clocks on the same strict DFN. One assigns a single
state to each wet region. The other also keeps a state on each side
of a permeable face, so an arrival retains which face it came through.
Both use independently integrated free volumes and passage areas.
The second clock divides each region's volume between its central and
face states with a specified geometric approximation.
The face states preserve the total resistance along each crossing.
They leave the eventual exit probabilities from regional centers
unchanged while allowing different arrival and residence times.

The reference solves diffusion on a Cartesian lattice of free probe
centers. A lattice edge is present only if the complete segment clears
every expanded atomic ball. The walls reflect and the two end planes
absorb. All models use the same five axial starts in each tube and a
diffusivity of 0.04 nm²/ns. The primary system is the full square-window
passage at a probe radius of 0.4 Å. The held-out system is the
[two-chamber tube](../two_chamber_tube/index.md) at 2.03125 Å.

## Exiting at the right place and exiting at the right time

| Tube and starting point | Cartesian reference (ns) | One state per region (ns) | Entry-face states (ns) |
| --- | ---: | ---: | ---: |
| Straight tube, near low end | 1.021 | 1.666 | 1.662 |
| Straight tube, middle | 8.945 | 12.123 | 12.119 |
| Straight tube, near high end | 1.021 | 1.712 | 1.708 |
| Two chambers, near low end | 0.315 | 1.394 | 0.697 |
| Two chambers, middle | 1.741 | 2.394 | 2.375 |
| Two chambers, near high end | 0.315 | 2.507 | 2.475 |

Across all five starts, both clocks give exit probabilities within
2.46 percentage points of the reference. Their mean exit times exceed
the prespecified 10% error tolerance. Entry-face states improve some
near-mouth predictions, while the result still depends strongly on
the tetrahedral subdivision.

In the two-chamber control, adding four buried atoms changes the
triangulation and preserves the space available to the probe. The
entry-face predictions at the two symmetric near-mouth starts become
0.604 ns on both sides. The common reference is 0.315 ns. Changing the
mesh reduces the asymmetry and the timing error, while the integrated
free volume agrees across both meshes. The experiment separates
reliable exit ownership from the additional transport assumptions
needed for a physical clock.

## Resolution and reproduction

Across the last two Cartesian grids, mean exit times changed by up to
2.61% in the straight tube and 0.89% in the two-chamber tube. Exit
probabilities changed by at most 0.084 and 0.191 percentage points,
respectively. The finest spacings were 1/512 and 1/256 nm. The
reflected quarter-lattice used at 1/512 nm reproduces the full lattice
on the shared 1/64 nm control. The grid comparisons measure resolution
sensitivity. The separately reported linear-solve residuals are
smaller than these differences.

The frozen download includes the five launch profiles, both conditional
exit times, input and source hashes, local volume intervals, and
the buried-site control. The following commands reproduce the
individual results from the repository root.

```bash
python -m devtools.benchlab.tube_diffusion_reference straight straight-base.json
python -m devtools.benchlab.tube_diffusion_reference straight straight-final.json --folded-grid 512 --extend straight-base.json
python -m devtools.benchlab.tube_diffusive_clock straight straight-final.json straight-clock.json
python -m devtools.benchlab.tube_diffusion_reference two_chambers chambers-reference.json
python -m devtools.benchlab.tube_diffusive_clock two_chambers chambers-reference.json chambers-clock.json
python -m devtools.benchlab.tube_diffusive_clock two_chambers chambers-reference.json buried-clock.json --buried-control
```

{download}`Frozen tube diffusion and DFN comparison <diffusive_clock_v1.json.gz>`

## What changes when the clock measures first departure from a band?

Place transverse landmarks along the tube. From one landmark, the
probe wanders between its two neighbors until it first reaches either
of them. That time defines one step of a reduced transport model.
Because the stopping planes are separated, a microscopic recrossing
of the launch plane does not register as a new arrival.

For each band we solve the local diffusion problem on the same
Cartesian lattice used for the whole-tube reference. One model starts
each new step uniformly across the launch section. The other uses the
distribution arriving from the previous side before escape from the
upstream band. We test two landmark spacings in each tube. The
registered DFN supplies the original region and face identities at the
landmarks. The time and exit laws come from the local diffusion solves.

| Tube and axial spacing between landmarks | Worst time error, uniform restart | Worst time error, entry-side restart |
| --- | ---: | ---: |
| Straight, 1.875 Å | <0.001% | <0.001% |
| Straight, 0.9375 Å | 0.176% | <0.001% |
| Two chambers, 2.5 Å | 0.359% | 0.271% |
| Two chambers, 1.25 Å | 0.910% | 0.468% |

Errors compare the reduced model with a direct spatial solve for all
five starts on each tube. Exit probabilities differ by at most
0.042 percentage points. Using the side of entry reduces the
worst mean-time error on the two-chamber tube, while even uniform
restart keeps it below 1%.

Local time distributions show more structure. For the wider center
band of the two-chamber tube the mean is 0.344 ns and the conditional
standard deviation of departure through either side is 0.212 ns.
An exponential waiting time with the same mean has standard deviation
0.344 ns. In the finer two-chamber bands, switching the incoming side
changes a local exit probability by up to 1.31 percentage points.
The largest local mean-time change between grids is 4.99%. The
download includes the conditional moments and Laplace transforms of
the central bands.

These results qualify the reduction of the tested spatial models to
axial bands. A transport model that constructs the local time laws
from arbitrary wet regions and their permeable faces requires a
separate check.

```bash
python -m devtools.benchlab.tube_entry_bands straight straight-bands.json.gz
python -m devtools.benchlab.tube_entry_bands straight straight-fine-bands.json.gz --resolutions 512
python -m devtools.benchlab.tube_entry_bands two_chambers chamber-bands.json.gz
```

{download}`Finite-band diffusion and restart laws <finite_entry_bands_v1.json.gz>`
