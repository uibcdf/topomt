# Transfer local shape extent on a fixed physical course

This study under [#178](https://git.uibcdf.org/MolI/topomt/issues/178)
and [#38](https://git.uibcdf.org/MolI/topomt/issues/38) follows the
[subdivision counterexample](bent_trench_extent_protocol.md).

## Freeze the physical windows

Use a 0.25 nm lattice with atom and probe radii of half a pitch.
Repeat the [right-angle bend](bent_trench_width_control.md) using
the original supplied reference strips. For the second bend use
the integer-coordinate box $[-9,6]\times[-2,13]\times[0,4]$ in
lattice units. Keep the whole floor. Above it remove each column
in either of these ranges:

- $-9<x<1$ and $|y|<2$.
- $1\le y<13$ and $|4x-(y-2)|<\min(14,6+y)$.

The outgoing centerline follows $x=(y-2)/4$, and its nominal
half-width increases in increments of a quarter pitch up to
3.5 pitches. The narrow reference strip spans $x=-7.5$ to $-3.5$
at $y=0$. Use $y=6$ to $11$ for the oblique wide strip. Place
courses one quarter pitch below the roof. Use a connector
through $(-1,0)$ and $(0,2)$ in the second bend. Check all route
segments and the blocked endpoint chord independently of DFND.

For each straight physical window use sections at fractions
$1/4$, $1/2$, $3/4$ of the complete specified course segment.
Use its tangent for the section normal. Establish the two
shape observations by bounding depth and width over the
straight windows from every expanded atomic sphere. Retain
the connector, the ends of the runs and any unsupported parts
as unassigned. Use all-atom test points at the connector and
ends. Each shape also has a strictly clear independent box.
Use the original narrow and wide reference boxes for the
right-angle case. In the oblique case use the same narrow box
and the wide box $[0.5,2.5]\times[6,11]\times[17/16,4]$ in pitch units.

## Measure the same support under two partitions

Cut at the fixed longitudinal limits, using $x$ in the narrow
arm and $y$ in the wide arm. Within each window select a part
only when it intersects the connected section patch containing
the course at every fixed physical station. Scope a claim to
its own window. Preserve overlap and unassigned space. Report
the independent box coverage and compare all coarse-sector
volumes with the independent lattice calculation. Use the
opening incidence and exact all-atom witnesses to check the
connector and the two ends.

For the finer partition add a cut at the seven-eighths
position in the narrow run and at the one-eighth position
in the wide run. Those cuts are only for measurement. Identify
each refined part's original owner using its sector signs
and a verified free witness. Aggregate volumes and opening
incidence per original part. Keep the fixed physical
section witnesses and support. No resampling takes place
when changing the measurement layout. Agreement qualifies
the same declared support and its readback at the tested scale.

## Read the estimates on the original pocket

Exercise the public partition and route queries through
the original `Topography` feature ID. Preserve the two local
observations, their volumes and the explicit remainder.
Check the live capture, save/readback under pm and the same
queries after renaming the parent and mouth. Keep occurrence,
geometry, probe, and result identity in the live evidence.
The shape observations use supplied measured windows and have
the status of a BenchLab interpretation.
