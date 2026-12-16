# Which arm can use the window?

**Pre-run protocol for [#180](https://git.uibcdf.org/MolI/topomt/issues/180),
16 December 2026.** Extend the [straight-route study](route_enclosure.md)
to transverse sections of a prescribed bent path. Freeze the targets
before measuring sections with DFND. Keep the existing BenchLab unit
and public catalogue intact.

## Controls and independent construction

Use the [open U](../../docs/content/benchlab/synthetic/open_u_channel/index.md)
at `fb0c9ca`, including its received coordinates, 1.88 Å argon radii and
1.4 Å probe. Keep the original 104 atoms as one control. For the second,
remove only PDB serials 92, 93, 97 and 98 at $x=9$, $y=±1.5$, $z=6,9$
in Å. Preserve source IDs and recompute the center hull. The eight box
corners survive. Predict one connected interior in both cases, two upper
openings in the first and one additional opening on the right in the
second. Check both with independent power cells.

In the plane $y=0$ connect the left upper mouth to the right one along
the lines $x=±4.5$ and the bridge at $z=4.5$ Å. Bevel each corner by
joining $(±4.5,5.1)$ to $(±3.9,4.5)$ in $(x,z)$. Check the five full
segments against every expanded sphere. At each station consider **only
the connected free part of the section containing the station**. Record
all incident physical openings elsewhere on that plane separately.

## Predictions independent of the measured graph

Use horizontal cuts through both vertical arms at 5.5, 6, 7.5 and
9.5 Å. Each plane has two route stations. Let $a=1.5$ Å, $R=3.28$ Å
and $h=√(R^2-a^2)$. Use the actual binary64 nm values of the PDB and
radii in all comparisons.

* The unchanged $y=±4.5$ faces and left face are sealed by the 3 Å
  grid. On the right face of the modified control the window is open
  exactly between $3+h$ and $12-h$. The two arms communicate on a
  horizontal section below $9-h$ over the tested height range. Above
  that threshold a row on $x=0$ separates them. Equality blocks
  passage under the strict clearance rule.
* For a barrier, cover the full line across $y$ at the specified $x$.
  On $|y|≤2.5$ Å the nearest inner row is at most 1.5 Å away in $y$.
  Outside that band the outer row is within 2 Å in $y$ and at most
  1.5 Å in height. For access, test complete all-atom segments on
  $y=0$. The open window therefore serves both arms only within a
  narrow interval of width $6-2h$. At 7.5 Å only the right station
  can use it. Both stations still reach it through the full 3D U.
* Check both sides of all three thresholds in the modified control.
  Use rational offsets at most $10^{-10}$ Å from each analytic root.
  The estimator receives a plane and stations, with no opening IDs,
  barrier positions, predicted incidence or public labels.
* On the bridge cut $x=0$ expect no hull exit. At the two bevel
  midpoints $(±4.2,4.8)$ Å cut perpendicular to the bevel. The lines
  $z=9±x$ meet the opposite upper opening near $|x|=3$ Å. At $x=0$
  they cross a completely blocked row at $z=9$. Expect the opposite
  upper opening on the plane and no exit from the station in either
  control. Check the section at every station independently of the
  number of reachable 3D exits.

## Acceptance

Require agreement on each named outlet and on whether the two arm
stations are connected within every horizontal cut. Check the side
window independently of both end openings. Validate native node and
hull witnesses, section boundary witnesses and the public ownership
map. Repeat using the Python and Rust strict clipping backends on the
same mesh with one worker. The section experiment runs in Python.
Check centered and obstructed stations, tangency and a section with
several free intervals on a single edge. Reject unsupported inputs.

A prescribed tangent at a bevel is part of this test. These isolated
cuts cannot establish a continuous profile on a general curved path.
Keep decisions about morphology and implementation changes separate
from the measurement. Report apparent discrepancies before any change
to DFND, the checker or public promotion.
