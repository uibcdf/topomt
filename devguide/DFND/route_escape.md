# Can a probe leave a channel sideways?

**16 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180) ·
[protocol](route_escape_protocol.md) · [previous review](confinement_and_percolation_review.md)**

A **ray** asks whether a probe center can move from a point in a
straight line in a chosen direction. Increase each atomic radius by the
probe radius and test the line up to its first crossing of the hull of
atomic centers. Even tangency blocks the path. Here the ray lies in a
plane across a selected route. Its destination can be a terminal of
that route or the mouth of another arm.

![In both sections a straight ray hits a wall. In the left one a short turn clears the obstacle and reaches the north opening. In the right one the wall spans the section.](../evidence/dfnd_route_escape_v1.png)

The figure shows two parallel sections of the [four-arm crossing](../../docs/content/benchlab/synthetic/four_arm_crossing/index.md)
along the west–east route. The orange ray stops in both. At 0.32 Å
from the junction, the green path moves up by 0.25851 Å and then heads
north. At 0.40 Å the wall closes the passage **in this plane**. The
three-dimensional channel still has all four mouths.

## What the measurements support

Keep the ray as a cheap positive witness. A failed ray cannot establish
lateral confinement. The detector and the public topographic features
are unchanged. The distinction between *another arm* and *a broad
opening to the exterior* still requires knowing where the path ends.

Each cell below counts **station and opening pairs**, once per
trial, even if several rays reach the same opening. Two normals at
the same position count as different trials. The reference allows
any continuous path in the station's connected part of the plane.

| Control | Trials | Reference accesses | Four transverse rays | Projected patch directions alone | Four rays plus one-turn follow-up |
| --- | ---: | ---: | ---: | ---: | ---: |
| [120° bend](bend_sections.md) | 36 | 3 | 2 | 0 | 2 |
| [Y](../../docs/content/benchlab/synthetic/branched_tube_y/index.md) | 8 | 1 | 1 | 1 | 1 |
| Four-arm crossing | 15 | 22 | 18 | 14 | 22 |
| [Paired junctions](../../docs/content/benchlab/synthetic/paired_channel_junctions/index.md) | 28 | 20 | 16 | 12 | 20 |
| **Total** | **87** | **46** | **37** | **27** | **45** |

The four rays recovered 35 of 43 side accesses and two of three
terminal accesses. Projecting each DFN boundary patch witness into
the plane added no distinct access. Of 530 distinct directed tests
within trials, 51 had a clear crossing. All positive destinations
agreed with the independent physical partition. The follow-up used
these same controls after seeing the misses. The totals are counts
on these specific supports, with no inference of predictive accuracy.

**The terminal pair matters.** At the center of the crossing the
north and south arms are lateral on a west–east route. Selecting
south–north makes east and west lateral. On the Y, the north opening
is reachable at the center on the west–east route. Switching to
west–north makes north a terminal and the new diagonal section has no
accessible exit. A route change can change both the question and the
section. The bend never borrowed an exit from the adjacent pocket.

## Two different reasons for missing an exit

**An unsampled direction.** On the bend at $255L/256$, with secant
half-span $L/8$, the archived connected section reaches the final
mouth. The [segment test](../../tests/test_route_escape.py) confirms
a straight line to its boundary witness. Neither proposed set samples
a successful direction there. Even with the shorter secant, the exit
that the rays do find is a terminal.

**No straight direction works.** On both grids take a plane 0.32 Å
from a junction and start at height zero. For either available side
arm, let $u$ run from the center at 0 to the mouth at 5 Å, with height
$z$. The expanded radius is $R=2.1875$ Å. At $u=5$, the atoms at
$z=\pm2.5$ constrain the height to

$$
|z|<2.5-\sqrt{R^2-0.32^2}<0.36\ \mathrm{Å}.
$$

At $u=2.5$, a side atom excludes the interval $[-h,h]$ with

$$
h=\sqrt{R^2-(2.5-0.32)^2}>0.18\ \mathrm{Å}.
$$

Every straight line from the origin to the opening has less than
0.18 Å of vertical displacement halfway along it. Adding more ray
angles cannot help. The earlier predicted step of 0.20 Å works.
At 0.40 Å offset the middle obstacle covers even $|z|\leq0.36$ Å.
The vertical neighbors on that same line cover the remainder up to
the hull. The [tests](../../tests/test_route_turn.py) verify the
actual atom positions and strict inequalities in both orientations.

## Finding a turn without supplying the step length

The [exploratory follow-up](../../devtools/benchlab/route_escape.py)
tries the eight ordered perpendicular pairs among the four signed
axes only where none of the four rays succeeded. For step axis $e$
and forward axis $d$, find a small positive $s$ for which the ray
from $p+se$ clears all expanded balls. For each displacement
$w=c_i-p$, the minimum squared distance minus squared expanded radius
on that forward half-line is

$$
\|e\|^2s^2-2(w\cdot e)s+\|w\|^2-R_i^2
-\frac{\max(0,w\cdot d)^2}{\|d\|^2}.
$$

The nonpositive interval excludes step lengths. Merge these intervals
with outward-rounded roots. Try the midpoint of the first remaining
gap before one probe radius or the hull, whichever is closer. Check
the short connector and the finite ray separately. The step length
comes from geometry. The probe-radius cap is an exploratory choice.

At 59 stations without a direct hit, 472 ordered pairs produced 16
paths to eight additional side accesses. Each was checked against all
atoms and joined to the named mouth center by a free segment on the
same hull face. Both signs of the vertical step worked. A blocked
connector, an obstruction beyond the hull, another possible gap or
a different choice of axes can leave a true exit undetected. The
experiment also skips partial successes where an additional exit
might exist.

## Cost and decision

Seconds for one sequential run on Ixtlilton. Timings are indicative.
The last column is a separate follow-up on the same controls.

| Model | Two DFND calls and public checks | All ray proposals | DFN location including terminals | Independent segment replay | 3D and section checks | Extra turn search |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Bend | 3.937 | 0.231 | 0.065 | 9.294 | 19.309 | 0.580 |
| Y | 1.563 | 0.019 | 0.068 | 0.374 | 8.147 | 0.063 |
| Crossing | 0.422 | 0.021 | 0.214 | 0.136 | 13.217 | 0.059 |
| Paired | 0.414 | 0.038 | 0.221 | 0.225 | 13.188 | 0.104 |

The ray times include integer geometry, direction generation, projection
and record construction. The independent replay recomputes each finite
segment. The bend reuses previously verified sections. The turn times
include search and checking the two legs, with terminal attribution
checked afterwards. These are additional experiments on supplied
routes. They do not measure a default query or protein scaling.

For #180, **keep the default unchanged**. The four rays are the most
promising first test on a selected route. Projection added work here.
A universal one-turn pass spent most of its time on the bend without
adding a hit. If the only question is access to a third mouth, a
two-mouth channel can skip that search entirely. This leaves open
whether it is confined. For other cases, test whether a plane can
meet any nonterminal opening before tracing rays. Use the opening
support and secant, preserve exact ties as unresolved and compare
cost including mouth lookup. Check the paired
grids and existing end cases again, then a fresh branch geometry.
Avoid using a negative ray result or a count of hits as a classifier.

## Reproduction and scope

The protocol was fixed at `ae968c4`. The [first replay](../../devtools/benchlab/route_escape_study.py)
and [four records](../evidence/dfnd_route_escape_v1/) are at `5287cf9`.
The [figure](../../devtools/benchlab/plot_route_escape.py) and one-turn
control are at `dc8d52d`. Archive digests are pinned in the tests.
Each record retains the model, opening map, orientations, source
patches, deduplicated rays, strict graph identities and attribution.
Use the original PDB query for the bend to preserve the saved result
key. The other controls use their exact received atom lists. Python
and Rust agree on the strict graph and the public channel inventory
for each case. The checker matches 328 node and 33 hull witnesses.
Each of the 51 new direct crossings has an independent opening check.

Use the [one-worker setup](square_window_passage.md#evidence-and-reproducibility)
and a new private scratch directory `T`. The two shared proof files
are pinned by SHA-256 in the runner. Omitting the certificate argument
asks for fresh construction. The other two controls regenerate proofs.

```bash
D=/fast_data_2/MolI/topomt/local_data/benchlab
python -m devtools.benchlab.route_escape_study curved_tube_120 "$T/bend.json.gz" --certificate "$D/further-concavity-controls-2026-12-05/curved_tube_120/1_4/certificate.json"
python -m devtools.benchlab.route_escape_study branched_tube_y "$T/y.json.gz" --certificate "$D/catalog-topology-2026-12-05/branched_tube_y/2_4/certificate.json"
python -m devtools.benchlab.route_escape_study four_arm_crossing "$T/cross.json.gz"
python -m devtools.benchlab.route_escape_study paired_channel_junctions "$T/paired.json.gz"
python -m pytest --receptor=llm -s tests/test_route_escape.py tests/test_route_turn.py
python -m devtools.benchlab.plot_route_escape "$T/figure.png"
```

The four primary runs took 37.23, 12.81, 16.41 and 16.58 s respectively.
The largest peak RSS was 337,208 KiB. All 60 focused tests passed in
60.85 s, including public reading, junction, section, earlier escape and
report tests. Repository Ruff and focused mypy checks passed. The
[normal checkpoint](../forgejo_receiving_2026_11_20.md) retains full-suite,
platform, distribution and remote CI qualification.
