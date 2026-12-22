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
