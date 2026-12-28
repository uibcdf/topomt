# Two chambers with terminal mouths and a central throat

Can both chambers communicate with the exterior while remaining closed to
each other inside the molecule? Twelve atomic balls form three square
rings. The larger balls in the middle ring narrow the passage between the
chambers. The end rings each have a wider opening. The [sealed dumbbell](../dumbbell/index.md)
provides the complementary control with enclosed chamber centers.

## Input and independent prediction

The {download}`versioned ball model <input_v1.json>` supplies every center,
radius and source atom ID, the two chamber anchors and both mouth centers in
nm. Use these explicit radii. The end balls have radius 2.5 Å and the middle
ones 3.125 Å. The center hull is the box with end faces at $x=\pm5$ Å and
side faces at $y,z=\pm3.75$ Å. Its eight corners are end-ring atoms. The
middle four atoms lie on its longitudinal edges. The experiment is static
and a probe touching an atomic ball is excluded.

At fixed $x$, moving toward the axis increases the distance to the nearest
corner of each ring. Thus every habitable position in a cross-section can
reach its center. Along the axis the all-atom clearance in Å is

$$
c(x)=\min\left(\sqrt{x^2+2s^2}-R_m,\;
                  \sqrt{(d-|x|)^2+2s^2}-R_e\right),
$$

with $s=3.75$, $d=5$, $R_m=3.125$, and $R_e=2.5$, all in Å. On either
half-axis the first term increases toward the end and the second decreases.
Their minimum attains its smallest value on any closed subinterval at one
of its ends. This gives two physically distinct thresholds.

| Path or opening | Limiting probe radius (Å) | How the bound is attained |
| --- | ---: | --- |
| Left chamber to right chamber inside the hull | $\sqrt{2}s-R_m \simeq 2.17830$ | Every path crosses the middle plane. Below the limit, the straight axial segment joins the fixed chamber centers. |
| Each chamber to its own terminal face | $\sqrt{2}s-R_e \simeq 2.80330$ | The face center is its last free position. Below the limit there is an axial route from the adjacent chamber. |

Both chamber anchors at $x=\pm3.125$ Å remain free at the largest test
radius, 2.85 Å. The lateral faces stay covered at all four probes. Every
point on either half of a side face lies within $\sqrt{(d/2)^2+s^2}$
of an atomic center on that rectangle. Even the smallest expanded ball
has radius $2.5+2.15$ Å, which exceeds this distance.

| Probe (Å), decreasing | Expected finite regions | Expected openings and their owners |
| ---: | ---: | --- |
| 2.85 | 2 | Both chamber centers are enclosed. |
| 2.78 | 2 | Each chamber reaches its own end. |
| 2.20 | 2 | The chambers still reach different ends. |
| 2.15 | 1 | The joined interior reaches both ends. |

The middle plane and the terminal faces are covered at their respective
thresholds by the strict contact rule. The two middle rows test a specific
failure mode. Joining chambers through a common exterior would give one
component even though no path between them stays inside the hull.

The independent power-cell validator checks every region and boundary opening
in the box at each probe. The {download}`reference results <reference_v1.json>`
give the region owning each chamber and opening, the three axial segment
checks, and the model and topology certificate hashes.

At a probe radius of 2.03125 Å this geometry also serves as the held-out
[diffusion clock control](../square_window_passage/diffusive_clock.md).
The test compares both mouth outcomes and exit times on the original
and buried-atom triangulations.

## What DFND observes

Both strict backends reproduce all four rows, including the owner of each
mouth. At 2.78 Å a probe starting in the left chamber can exit through the
left end. The right end is already open, but that chamber cannot reach it.
At 2.15 Å the two interior branches join. Both terminal openings survive
as distinct parts of the boundary.

The left chamber center accommodates a probe up to a limiting radius of
about 3.03054 Å. Its route to its own end passes at 2.78 Å and fails at
2.85 Å. Its routes to the other chamber and the far end pass at 2.15 Å
and fail at 2.20 Å. These are three different measurements on the same
fixed geometry. The independent model places both route thresholds inside
the corresponding measured intervals.

The [local window comparison](../chamber_with_staggered_arm_closures/local_windows.md#transfer-to-two-connected-chambers)
uses this tube as a reserved transfer. It finds the central separator
from the clearance profile and preserves the terminal mouth of each
chamber after cutting that interface in the open partition.

The [moving throat control](moving_throat.md) asks whether two different
constrictions can give the same crossing graph. It also tests what a
second probe can recover.
The [automatic search](adaptive_throat.md) finds a useful second
radius on those controls and a five-ring tube.
The [competing closure study](mouth_competition.md) tests how to
recognize when that search has too little evidence to assign sides.
The [same tube on a different mesh](buried_split.md) shows how two
rooms can separate while every pair of neighbouring tetrahedra keeps
its crossing. [Measuring both rooms](throat_volumes.md) shows how
much of a single wet node can belong to each side before closure.
The [motif extent audit](motif_extent_audit.md) compares admissible
cuts and reads the axial throat from a registered parent on both meshes.
The [inferred chamber study](inferred_chambers.md) uses that throat
to place the cut and measure both three-dimensional rooms.
The [rectangular tubes](rectangular_throats.md) test when a single
limiting throat can hide a third room. They also show how a probe
can still fit in a room after it stops fitting at the midpoint.
The [four-room channel](axial_chain.md) has two interior chambers
without an exterior mouth. Follow their shared passage as two
throats close together.
The [atom study](chamber_atom_roles.md) asks which atoms a probe in
each room can touch and how much of each surface it can reach.
The [route study](axial_path.md) finds the same limiting radius on
both meshes and tests a turn in a second tube.
The [automatic opening study](opening_points.md) recovers both end
centers on the four-ring controls and finds a widest route in the bend.
The [transverse sections](apertures.md) measure the room around the
probe center and test whether the narrowest section stays put.
The [capacity and depth study](core_fields.md) locates the two
capacity peaks and tests how hop depth responds to a change of mesh.

The [system notebook](system.ipynb) plots the twelve centers and their axial
clearance, then recomputes the complete independent reference. The
[DFND notebook](dfnd.ipynb) checks each backend, follows the two branches
and shows how to read a probe-radius dendrogram. Run either notebook in
a TopoMT source checkout. The study uses explicitly supplied ball radii
and measures the strict DFN before feature classification.
{download}`Download the system notebook <system.ipynb>` ·
{download}`Download the DFND notebook <dfnd.ipynb>`.

```{toctree}
:hidden:

system
dfnd
moving_throat
mouth_competition
axial_path
core_fields
motif_extent_audit
inferred_chambers
rectangular_throats
axial_chain
chamber_atom_roles
```
