# A channel with a blind side arm

A probe can enter this side arm from either end of the main channel. To
leave the arm it must cross the same interior window again. What evidence
in the DFN distinguishes this geometry from a corridor that rejoins the
channel farther along? Try opening one site in the
[companion case](../channel_with_rejoining_side_arm/index.md), or compare
both geometries in the [worked notebook](side_arms.ipynb).
{download}`Download the Jupyter notebook <side_arms.ipynb>`.

## Where can the probe go?

Two exterior mouths lie at opposite ends of an east–west passage. A side
arm leaves the passage through the left gate, bends right and ends above
the closed right gate. We chose a point near its end before computing the
DFN. All four inputs use a 7 × 7 × 3 lattice with spacing 2.5 Å, atoms of
radius 1.25 Å, and a spherical probe of radius 0.9375 Å. Paths stay inside
the atomic-center hull. The gate windows are **interior sections**.

| Open gates | What the independent validator finds | Public features at the same probe radius |
| --- | --- | --- |
| Left | The distal point can reach both mouths. Cutting out the left junction box separates the west arm, east arm and blind arm. | One `Channel` with two child `Mouth` features. |
| Neither | The distal point still fits the probe, but its whole region is enclosed. West and east remain connected. | The same two-ended family and one `Void`. |

The independent checker uses all expanded atoms to test the whole hull.
It also checks the complete transverse plane through the gates. Each
occupied site covers its square tile. At a vacant gate the closest
obstacle in an in-plane direction $u$ has squared distance
$L^2+\rho^2-2L\rho m$, where $L$ is the spacing, $\rho$ the distance from
the gate center and $m=\max(|u_x|,|u_z|)$. Within the tile,
$\rho\le L/(2m)\le Lm$, so the distance decreases outwards. The strictly
free part of that tile forms a single window around its center. Adjacent
layers lie at least one spacing away. Of the 21 tiles, only the left gate
has such a window in the blind geometry. Closing it covers the whole
plane. [Frozen protocol](protocol.md) · {download}`Atomic input for all four states <input_v1.json>`
· {download}`Independent all-atom reference <reference_v1.json>`
· {download}`Reference with the left gate blocked <left_blocked_reference_v1.json>`.

## What can the graph distinguish?

Of the channel's 55 wet DFN regions, 35 lie on at least one mouth-to-mouth
route that never repeats a region. The other 20 form one connected group
attached to that through passage at region 42. All four regions containing
the distal witness lie in this group. We computed the routes on the original
DFN, including seams, before locating the witness. Region 42 also contains
the independently fixed center of the left junction. Its free witness is
1.25 Å from that center along the side arm. This locates the attachment on
the thin control. The full spatial extent of the junction remains open.

The two atomic gates remain useful even though only two hull mouths exist.
A walk from either entrance has just one possible remote mouth, so counting
competing exits cannot locate this three-arm junction. On the measured
input, public `Topography` exposes the channel and both mouths. Its motif
list contains no side-arm or junction assignment. Python and Rust give the
same regions, contacts, named paths and public families.
{download}`DFND profiles for both states and backends (JSON.gz) <blind_dfnd_v1.json.gz>`.

To reproduce the independent reference and one DFND profile from the checkout:

```bash
python -m devtools.benchlab.side_arm_reference blind reference.json
python -m devtools.benchlab.side_arm_study blind dfnd.json --backend python
```

```{toctree}
:hidden:

protocol
side_arms
```
