# Passage through a simple cubic lattice

Can a probe cross a block of spheres and still be confined inside it?
**Yes.** With a radius of 1.875 Å the probe crosses the block along
each axis. Halfway through, it has to stay in one lane for 3.75 Å.
DFND calls the connected space `Percolating`.

The 27 sites fill a $3\times3\times3$ lattice at 5 Å spacing. Each
sphere has radius 1.25 Å. Compare the [three-sided lattice](../pathological_perfect_cube/index.md),
where the positive sides are largely open. Here we test all three
pairs of opposite faces of a complete block. The center must stay
inside the block between entry and exit.

| Probe (Å) | Connected free regions | Physical openings | Axes crossed | Features in `Topography` |
| ---: | ---: | ---: | --- | --- |
| 0.625 | 1 | 1 | x, y, z | 1 `Percolating` |
| 1.250 | 1 | 24 | x, y, z | 1 `Percolating` |
| 1.875 | 1 | 24 | x, y, z | 1 `Percolating` |
| 2.500 | 8 | 0 | None | 8 `Void` |
| 3.125 | 0 | 0 | None | Empty |

## One opening can reach both sides

At 0.625 Å the free part of the boundary wraps around the block. Entry
and exit are on opposite sides of one continuous opening. At 1.250 Å
neighboring expanded spheres touch. The free surface splits into four
windows per face while the interior remains connected. In all three open
cases the resident component has zero nonpermeable boundary carrier
faces. The [current rule](../../../dfnd/classification.md) registers no
`Mouth` children for this family.

The [boundary query](../../../user/reading_topography.md#can-the-probe-cross-the-tube-without-going-outside)
also works for this block. Select the nine source atoms on each of two
opposite faces. At 0.625 Å one opening belongs to both sides, and its
remaining patches cover parts of the other faces. At 1.250 and 1.875 Å
the two faces each contribute four distinct openings. The same
component has sixteen additional openings on the other four faces.

## Where can the probe change lanes?

Follow the line $y=z=2.5$ Å from left to right. The
[system notebook](system.ipynb) shows three cross sections. In the
central half of the block, $|x|\le 2.5$ Å, the four edges of the
square $0\le y,z\le 5$ Å are fully covered exactly when the following
inequality holds, with all lengths in angstroms.

$$x^2 + 2.5^2 \le (1.25+r)^2.$$

The edge midpoints are the last positions to close. When they are open
the probe can travel straight from the line to a lateral face.
At 1.250 Å only the plane $x=0$ blocks that sideways movement.
At 1.875 Å all four edges stay closed from $-1.875$ to $+1.875$ Å.
By symmetry this holds in all four lanes. Any crossing between the
two x faces must traverse the band. The probe can change lanes again
beyond it. This result uses the geometry of these squares and the
specified direction. A general channel needs its own wall evidence.

## Could the probe bypass a blocked lane?

**It can bypass any one of the four.** In the [route notebook](lanes.ipynb)
we hold the entry and exit points fixed at the centers of two opposite
windows and try all 16 combinations of closed lanes at 1.875 Å. Even
when three lanes are closed, a verified path remains through the fourth.
The [separation argument](lanes_protocol.md) applies to the four together.

The band contains 27.29769 Å³ of free space for the probe center and
98.17477 Å² of exposed wall on the expanded atoms. The four lanes share
one central wall atom. We can assign its different patches to the lanes
without counting any patch twice. The two end regions where paths can
switch lanes belong to the whole crossing. This analysis preserves the
single registered `Percolating` feature.

The [fixed-point query](../../../user/reading_topography.md#can-the-probe-go-around-a-blockage)
repeats the experiment on the strict DFN. We block crossings on the
central plane in the chosen lanes, keeping every region. In 15 of
16 trials the centers stay connected. Closing all four leaves each
endpoint with 24 regions and 12 openings. Both ends still reach the
exterior. Reaching the other end inside the lattice is what fails.

At 0.625 Å a single original opening wraps around the block. The
complete cut still separates the points. Each side reaches different
patches of that same opening. Following its ID alone would miss the
loss of passage.

| Only lane left open (signs of y and z) | Length of the checked path (Å) | Fewest region crossings in this mesh |
| --- | ---: | ---: |
| `++` | 10 | 5 |
| `+-` | 20 | 6 |
| `-+` | 20 | 7 |
| `--` | 30 | 9 |

The lengths refer to the explicit paths in the notebook. The last
column comes from a separate search in the graph. The two symmetric
20 Å detours illustrate how the triangulation can affect the count.
Only the straight 10 Å path attains the distance between the endpoints.

## Do four windows meet at one junction?

With the 1.875 Å probe, lower a floor from the top of the block.
Until the floor reaches 1.875 Å depth the windows are separate.
At that depth contact still blocks passage. Just beyond it a probe
can take any of **four lateral passes**. All six pairs communicate,
including the diagonals. A single change in connectivity can therefore
come from several places.

In the [window notebook](top_sweep.ipynb) we shorten the spacing along
one axis by 0.078125 Å. The four windows now connect in two stages
about 0.051 Å apart. The [predictions](sweep_protocol.md) explain
why a coarse sweep makes these different geometries look alike.

## Does the window scale transfer to a rectangular lattice?

Stretch the original lattice along x to a spacing of 6.25 Å. Keep 5 Å
spacing along y and z and assign the atoms radius 1.5625 Å. The 1.25 Å
probe can follow the line $y=z=2.5$ Å between the two x faces.

At $x=0$ a window one probe diameter wide spans $-1.25$ to $1.25$ Å.
On each lateral face, an atom in the $x=0$ plane covers every possible
exit point within that window. In a 3 Å window, the probe can first move
to $x=1.40625$ Å and then travel sideways to $y=5$ Å at $z=2.5$ Å.
Both legs stay between the caps and clear every atom. The two strict
backends recover this change in access on the same route.

Download the {download}`rectangular model <rectangular_window_transfer_v1.json>`
and compare it with the [other window controls](../local_exits_and_walls.md#how-does-the-window-size-affect-escape).

## Check the result

The [predictions](protocol.md) came before the DFND run. The lateral
band calculation above is a follow-up. The independent power-cell
validator agrees with the region and opening partitions on both strict
DFND backends. At each radius twelve full straight lines were tested
against every atom. The closed cases also have a covering proof.
The [DFND notebook](dfnd.ipynb) recovers crossings from patch ownership
and follows the observations to their registered features. The archived
run used `shared_faces`, one worker, Python and no size filter.
The lateral band follows from the analytic model. The routine
`Topography` result contains no automatic confinement profile.
No external detector was run.

To inspect the study offline, keep the {download}`sphere model <input_v1.json>`,
{download}`checked observations <results_v1.json.gz>`,
{download}`system notebook <system.ipynb>`,
{download}`DFND notebook <dfnd.ipynb>`,
{download}`route profiles <lanes_v1.json.gz>`,
{download}`route notebook <lanes.ipynb>`,
{download}`window sweep <sweep_v1.json.gz>` and
{download}`window notebook <top_sweep.ipynb>` together in one directory.

```{toctree}
:hidden:

protocol
system
dfnd
lanes_protocol
lanes
sweep_protocol
top_sweep
```
