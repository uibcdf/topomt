# Which openings can the probe reach in a bend?

**16 December 2026 · [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180)
· [Spatial step 4](spatial_characterization_itinerary.md#4-follow-a-corridor).**

At the midpoint of the [120° tube](../../docs/content/benchlab/synthetic/curved_tube_120/index.md)
a transverse plane cuts both the channel and a pocket. A probe center
on the route can explore 9.284 Å² in this plane. The pocket contributes
another 7.887 Å² and an exit to the exterior. Adding them would
overstate the channel section by **85%** and give the channel a
spurious exit. This example uses a probe radius of 1.4 Å and the
shorter of two secants through the same neighborhood of the route.

Close to the last mouth, changing the secant can change whether the
probe reaches that mouth **while staying in the plane**. The 3D
channel remains connected to both ends throughout the study.

![The channel area and the extra area in the pocket at 15 stations. Near the last mouth the two secants give different intersection signs at stations 5 through 15.](../evidence/dfnd_bend_sections_v1.png)

Panel A separates the two owners of the free area. Panel B shows
sampled signed distances for the last mouth. Positive values establish
intersection. The dotted line marks the pair selected for the full
connectivity check in the follow-up. The two horizontal scales differ.

## Fixed route and first experiment

The [first protocol](bend_sections_protocol.md) uses 144 argon sites
of radius 1.88 Å and the convex hull of their centers. It holds
the [widest route](../../docs/content/benchlab/synthetic/two_chamber_tube/opening_points.md)
fixed. This 44-segment route of length $L = 26.93838$ Å (rounded)
was recovered from the two mouths without supplying the designed curve.
We rechecked every segment against all expanded atoms. Strict clearance
excludes tangency. Lengths in the records are in nm.

At a station $s$ on the route, form a plane through the station
perpendicular to the secant joining the positions at $s-h$ and
$s+h$, clipping to the endpoints. Use $h=L/16$ and $L/8$. The
[earlier study](transverse_apertures.md) defines the rounding of
positions and normals. The comparison holds the station fixed.

The Python and Rust strict DFNs agree on the region graph and on the
parent and mouth records checked here. The independent 3D partition
matches 142 node witnesses and 13 hull face witnesses on that common
graph. Each public mouth has support on the expected physical opening.

| Topographic feature | Region | Public mouth | Verified opening | Native patches |
| --- | --- | --- | --- | ---: |
| Pocket POC-1 | REG-2 | MOU-1 | PATCH-2 | 9 |
| Channel CHA-1, start | REG-1 | MOU-2 | PATCH-3 | 2 |
| Channel CHA-1, end | REG-1 | MOU-3 | PATCH-1 | 2 |

Each row below counts **planes** with at least one qualifying exit.
The last column allows any continuous path in the free section from
the station, including paths around obstacles.

| Positions | Planes | Exit anywhere | On a channel piece | Reachable from station |
| --- | ---: | ---: | ---: | ---: |
| Interior, $iL/16$ for $i=1,\ldots,15$ | 30 | 26 | 0 | 0 |
| $L/256$ from the start | 2 | 0 | 0 | 0 |
| $L/256$ from the end | 2 | 2 | 2 | 2 |

Every plane crosses the route once. The 30 interior planes contain
30 channel pieces and 30 extra pieces. **Every extra piece belongs to
POC-1 and reaches MOU-1.** At stations 2, 13 and 14 the count of pocket
pieces changes from 3 to 1, 2 to 1 and 2 to 1 as the span increases.
At stations 1 and 15 neither plane intersects the pocket. The channel
area minimum moves from station 4 to station 6. All 17 pairs agree on
which exits the station can reach. The last two columns coincide here.
The [U control](u_sections.md) shows why they must remain separate.

## Follow-up near the mouths

After the first results, we fixed a [second protocol](bend_terminal_protocol.md).
At each end take 32 positions $kL/1024$ inwards along the route, with both
secants. The fourth position repeats the original near-end control.
For station $p$, orient the normal $n$ so the route endpoint lies on
the negative side. For the connected free opening $O$ compute

$$
M = \sup_{x\in O} \frac{(x-p)\cdot n}{\lVert n\rVert}.
$$

An upper bound below zero excludes intersection. A lower bound above
zero proves intersection because the opening also contains the
negative endpoint. Retain an unresolved outcome if the bounds include
zero. The projection uses the free parts of the hull triangles within
their power cells. On a line of constant projection through a triangle,
squared distance to the owning site is convex. If any point is free,
at least one endpoint is free. This reduces the extrema to edge
intervals, with outward bounds on square roots.

| Opening | Intersections at $h=L/16$ | Intersections at $h=L/8$ | Different signs |
| --- | --- | --- | ---: |
| MOU-2, start | 1–3 | 1–3 | 0 |
| MOU-3, end | 1–15 | 1–4 | 11 |

All 128 signs resolve. At $k=4$, 0.10523 Å from each end, the
margins are −0.00464 and −0.00376 Å at the start, +0.32734 and
+0.02497 Å at the end. Equal arc distances can give quite
different exposure to the terminal opening.

For each of the 11 pairs with different signs, take the smaller
of the two certified distances from zero. Select the pair that
maximizes this value, as specified in the protocol. Only this
pair received the additional in-plane connectivity check. At $k=11$,
**0.28938 Å before MOU-3**, the normals differ by 10.635°.
Both planes cross exactly the same route point once.

| Half-span | Signed margin (Å) | Intersects MOU-3 | Can reach MOU-3 in the plane |
| --- | ---: | --- | --- |
| $L/16$ | +0.14319 | Yes | Yes |
| $L/8$ | −0.15776 | No | No |

The other ten pairs establish a change of intersection only.
This experiment supplies no continuous transition length or preferred
secant scale. Its positive case reaches an existing terminal mouth.
There is no evidence of an additional lateral opening.

## How we checked the sections

The [direct calculation](../../devtools/benchlab/bend_section_study.py)
partitions the free part of the hull polygon in the plane, labels
each piece by its 3D DFN component and follows its free perimeter
intervals to the registered mouths. We matched the original 30 sets
of positions, normals, witnesses, selected pieces and crossings before
attaching the archived area bounds. A [separate numerical replay](transverse_apertures.md#replay-and-qualification)
checked the current integrator against those bounds.

The [second construction](../../devtools/benchlab/bend_section_reference.py)
verifies the 3D certificate first. It slices each convex power cell
by intersecting its vertices and edges with the plane. It orders the
section vertices, tests vertices and edges against every expanded atom
with integer predicates, then joins the free edges at common vertices.
Within a power cell the excluded part is convex. A free point can see
a free vertex along a supporting direction. On a cut edge a visible
parent endpoint carries the checked 3D region and, on the hull, the
physical opening. This lets the checker locate the route station and
each witness independently of the direct partition.

Both calculations use the same atomic model and power-cell principle.
Their clipping order and connectivity implementations differ. They
agree on the full correspondence of pieces, owners and exits, including
the station and all 186 perimeter witnesses in the first experiment.
The follow-up reuses the Python graph and verifies both selected
planes by the two constructions. The tests include a coincident
bisector, strict contact and deliberate ownership and proof errors.

## Consequence for confinement

Keep the route, station, plane normal, secant scale and terminal
pair with each observation. Record which openings occur in the
plane, which belong to this component and which can be reached
from the station. Distinguish terminal exposure from lateral access
and preserve differences between scales. A sample with no reachable
outlet supports local enclosure in that plane. It cannot certify
a length of enclosed passage or define a whole topographic feature.

For the next test under #180 use the known side window of the U.
At fixed points on the two arms compare terminal and lateral access
under two secant scales against the known horizontal sections. Include
positions where a secant spans a turn. Review that distinction with
the maintainer before assigning morphology. The public catalogue
and DFND remain unchanged.

## Reproduction

The first protocol and checker are at `d58ae00`. The initial study and
follow-up protocol are at `5134683`. The [terminal runner](../../devtools/benchlab/bend_terminal_study.py)
and [plot](../../devtools/benchlab/plot_bend_sections.py) are at
`08198e8`. Use these commits for source identity. The records preserve
the attribution returned by the editable installation.

| Compressed record | SHA-256 |
| --- | --- |
| [Paired planes](../evidence/dfnd_bend_sections_v1.json.gz) | `4f1b2fe7685980f45c1ff69d360422c1e4c9bc7d64161dafd018b965a34fa8ca` |
| [End survey](../evidence/dfnd_bend_terminals_v1.json.gz) | `b6d86347ed79428787778704de550d5ba520c768be2412c66c7d7d625fbe150b` |

Use the [one-worker setup](square_window_passage.md#evidence-and-reproducibility)
on Ixtlilton, a fresh task directory `T`, strict shared faces and
no size filter. The shared certificate has file SHA-256
`8dcf33ab2bd4df87b6350240388b745751488dc76ce7a88619245a99bd12a9c1`
and canonical record digest
`ef84003ce0898f3a0952bba0dc0504e66c00fd8cbf9aecd0b9ca45d1e3aa981b`.
The follow-up and plot read the committed evidence.

```bash
CERT=/fast_data_2/MolI/topomt/local_data/benchlab/further-concavity-controls-2026-12-05/curved_tube_120/1_4/certificate.json
python -m devtools.benchlab.bend_section_study "$T/bend.json.gz" --certificate "$CERT"
python -m devtools.benchlab.bend_terminal_study "$T/ends.json.gz" --certificate "$CERT"
python -m devtools.benchlab.plot_bend_sections "$T/bend.png"
python -m pytest --receptor=llm tests/test_bend_sections.py tests/test_bend_terminals.py
```

On one low-priority CPU with Python 3.14.10 and SciPy 1.18.1 the
first study took 123.90 s and peaked at 332,228 KiB RSS. The end
survey took 39.72 s and peaked at 318,772 KiB. Both include
certificate verification. These measurements describe the development
checks on this input. The figure reproduced byte for byte.

The combined run passed 81 tests in 49.45 s (340,856 KiB peak process
RSS). It covers the paired cuts and end survey, U and straight
controls, openings, area integration, archived apertures, public
reading examples and report governance. Ruff, focused mypy, the
report index and the offline comparative checks passed. The full
suite, package, platform and remote CI checks remain on the
[normal checkpoint route](../forgejo_receiving_2026_11_20.md).
