# Confinement and percolation can coexist along one route

**Review for [#180](https://git.uibcdf.org/MolI/topomt/issues/180) · 16 December 2026.**
The [adopted hierarchy](taxonomy_architecture_decision.md#passage-and-confinement)
now governs interpretation. The [full lattice](../../docs/content/benchlab/synthetic/simple_cubic_lattice/index.md)
checks simultaneous passage and lateral confinement analytically.
The [route follow-up](route_escape.md) now checks physical destinations
on a bend and three branched controls. The [projection follow-up](boundary_projection.md)
compares area, orientation and solid angle on the same free boundary.

Keep routine DFND and the public catalogue unchanged. The best low-cost
observation so far is **where a probe can leave sideways** along a known
route. A positive result identifies a way out. The absence of a sampled
exit still leaves a question. Keep the expensive continuous checks for
BenchLab and specific disputed intervals.

## What the name tells the user today

[Shared-face DFND](../../docs/content/dfnd/classification.md#the-native-signature)
reports a topological family. A resident component with zero impermeable
boundary faces gets `Percolating`. Otherwise zero, one and multiple
physical openings on a resident component give `Void`, `Pocket` and
`Channel`. Here an opening is a connected free part of the **finite**
atomic-center hull. There is no thermodynamic-limit or periodic
percolation claim. A registered mouth and a physical opening have
separate identities. Preserve all opening records and ownership.

The [two lattices](../../docs/content/benchlab/synthetic/pathological_jittered_cube/lattice_exposure.md)
show why a user should be able to ask about confinement separately.

| Observation at probe radius 0.4 Å | Regular | Displaced |
| --- | ---: | ---: |
| Connected free regions / physical openings | 1 / 49 | 1 / 49 |
| Impermeable boundary faces | 0 | 19 |
| Current family / registered mouths | Percolating / 0 | Channel / 49 |
| Largest opening as a share of **open hull area** | 97.63% | 97.30% |
| Certified **free volume** with a full positive octant of direct exits | >73.31% | >73.76% |
| Inner entrance lines checked with a lateral barrier over at least 0.85 Å | 12 | 12 |

The [volume bounds](lattice_exposure.md#how-much-of-the-interior-offers-direct-escape)
use the tighter −5.4 Å cut. Both lattices support extensive direct
escape **and** enclosed entrances longer than a probe diameter. The
entrance proof uses lines through the actual openings. The remaining
36 small openings per lattice have no such length measurement here.
A minimum enclosed length of one probe diameter anywhere on the route
would accept all 24 tested entrances. This loses the distinction
between a short rim and sustained enclosure through the interior.

## Which evidence carries over?

| Question | What survives the controls |
| --- | --- |
| Can the probe travel between distinct exits? | Use the wet component and patch incidence. For a particular route check the full path and its endpoints. Count distinct physical openings even if a parent has no mouth children. |
| Is there a wall? | Use the boundary of the space available to probe centers. [Dry banks](passage_banks.md) help locate solid support. The [fully walled prism](square_window_passage.md) has no entirely dry bank. Partly accessible cells can carry the whole wall. |
| Is a route confined? | Locate entrance, interior and exit stretches separately. Retain transverse orientation, spatial scale, lateral exits and limiting atoms. In the dense tube an 11 Å wall barrier coexists with a bent through-path. A blocked chord alone would miss the detour. |
| Does a surface valley also have walls? | Yes. The [groove](passage_banks.md) has extended walls and a continuous upward exit. Its dry grouping changes when coplanar seams are resolved. Wall area and dry component size alone cannot decide confinement. |
| Is the lateral opening accessible from this arm? | Check the connected part containing the station. The [window U](u_departure.md) needs different excursions at the same height. A nearby branch may reach an opening that the station cannot reach locally. |
| Can a larger probe get trapped? | Follow a corresponding region across probe radii and check **all** exits. This asks a different question from lateral enclosure at one radius. See [anchored escape](../pending_proposals/dfnd_anchored_escape.md). |

For morphology I would describe a channel on the interval where a
verified transit route has sustained lateral enclosure into the interior.
For a broadly exposed passage through obstacles I would record the
extent of that exposure along and around the route. Report both where
they occur in different stretches. The physical extent supporting either
description matters. This review supplies no universal cutoff and assigns
neither whole lattice a new topographic feature.

## Three different percentages

Fix the probe, a free region $C$ of positive volume and the set of
openings of interest. Let $E(x)$ be the directions with a straight,
strictly clear path from $x$ to a first hull crossing in that set.

- **Volume with direct escape** is the volume fraction of $C$ for which
  $E(x)$ is nonempty. Use the union across openings. Adding fractions
  counts starts that see several mouths more than once.
- **Directional exposure at a point** is $|E(x)|/(4\pi)$ in solid angle.
  Its volume average answers a separate question about uniform starts
  and directions. Neither equals the probability for a walker on the DFN.
- **Open area share** describes how much of the free hull belongs to
  each exit. It has no weighting by the interior positions that see it.

Consider an ideal straight cylinder of allowed center positions, radius
$a$, length $L$, open at both ends. Every interior position has direct
axial escape. The first percentage is **100%** even for an arbitrarily
long tube. At the midpoint on the axis the two end disks subtend a
fraction $1-L/\sqrt{L^2+4a^2}$ of all directions, which tends to zero
as the tube length grows. A purely transverse path cannot escape.
This is why the terminal pair and the side of the passage matter.

## Trial of six rays and eight octants

[Protocol](direct_escape_protocol.md) at `b13036c` · [code](../../devtools/benchlab/direct_escape.py)
and [record](../evidence/dfnd_direct_escape_v1.json.gz) at `958fa8e` ·
[tests](../../tests/test_direct_escape.py).

From each strictly interior free point test the six signed coordinate
rays and the eight closed octants in the supplied frame. For a center
displacement $d=c_i-p$ and octant signs $s_j$ the squared distance
to the octant is

$$
\sum_{j=1}^3 \min(0,s_j d_j)^2 .
$$

A ray fixes two coordinates, so use their full squared offsets instead.
Require distance strictly greater than the expanded radius for **every**
atom. The test covers the unbounded ray or octant, which suffices up to
the first hull crossing. Failure could occur beyond that crossing.
Each clear octant guarantees at least 12.5% of all directions. Their
interiors are disjoint. A single ray certifies a path with no bound on
its angular width. These tests do not identify the mouth without also
locating the crossing on the original hull.

The numerical and exact integer versions agree on **3,402 decisions**
at 243 stations on 16 model and probe combinations. They check the
same geometric predicate. The table compares that predicate to the
earlier independent controls. The station counts carry no volume weight.

| Support | Directional result | Interpretation |
| --- | --- | --- |
| 135 stations on nine square prisms | Two terminal rays everywhere. All four lateral rays on 54 open sections, none on the other 81. Zero free octants. | Lateral rays recover the analytic profile at these stations. End atoms block every octant even with all four sides open. |
| Seven tube stations at each radius | Zero transverse rays. At 1.4 Å even the two axial directions fail at every point. | A continuous barrier comes from the wall proof. The bent path remains open. |
| Seven groove stations at each radius | Only the upward ray passes at every station. Zero free octants. | The upward strip is real. Requiring a whole octant would miss it. |
| Six points in the U | Upward escape at all six. The +x ray reaches the side at three, as predicted for horizontal sections. | At 5.5 Å on the left an [oblique straight exit](u_tilt.md) exists despite the missing side ray. |
| 24 nominal lattice entrances at −7.25 Å | No lateral rays, 23 pairs of axial rays and one inward ray alone. | One forecast of two axial rays failed. The nominal line can miss a real opening. |
| Same lines at −5.75 Å | At least one transverse ray on all 24. Zero free octants. | A transverse path appears before this test certifies broad exposure. |
| Same lines at −5.4 Å plus two interior reference points | The full positive octant passes at all 26 points. | This agrees with the independently bounded volume. The station count itself cannot establish that volume. |

**The failed prediction matters.** At (−2.75, −7.25, −2.75) Å in
the displaced lattice, source atom 36 blocks the −y ray before it
reaches the hull. Moving less than 0.12 Å sideways along a clear
segment connects to the earlier witness line for window (2, 2).
From there the segment out is free. The original line was selected
through a checked opening. The new protocol fixed nominal coordinates
instead. The [regression test](../../tests/test_direct_escape.py)
keeps both lines, the blocker and the short connection.

## Cost and recommended decision

On Ixtlilton with one low-priority CPU and preloaded arrays the median
time per **batch** of 6 to 37 stations was 0.160–0.385 ms across these
16 inputs (8 to 240 atoms). The U took 0.198 ms. Each median used nine
repeats of ten calls. The complete run including imports, model checks,
timing loops and exact replay took 4.15 s and peaked at 155,396 KiB RSS.
The numerical kernel uses work and temporary storage proportional to
stations times atoms. Batch large inputs. These costs exclude choosing a
route, locating exits and certifying an entire volume. The much more
expensive [minimum departure study](u_departure.md#cost-and-reproduction)
also admits bent paths and identifies each destination. The timings
cover different questions. Neither is a protein benchmark.

1. **Default.** Keep connectivity, residence, all physical openings and
   the present topological scope. No new work in routine DFND.
2. **When inspecting a route.** Try the cheap positive exit witnesses
   first. Keep the station, frame, interval, probe and opening identity.
   A free side path rules out complete lateral closure at that station.
   A free terminal path alone says little about the walls.
3. **When a decision needs stronger evidence.** Check the connected
   section or one slab at the declared scale. Reserve the full distance
   search and continuous wall certificates for calibration and review.
   Keep unsupported stretches unresolved.

Before considering a public descriptor under #180, choose a route-based
frame independently of the expected result. Test it on held-out curved,
offset and branched controls, retaining missed exits and ambiguous
orientations. A branch leading to another terminal can look like a leak
in one section. Require actual crossing ownership, a robust treatment of
near tangencies and measured end-to-end cost. Avoid a binary classifier
based on the number of rays or octants. This review makes no comparison
with third-party detectors.

Reproduce in the [same one-worker environment](u_departure.md#cost-and-reproduction)
using an empty task directory `T`. The archive SHA-256 is
`01981105c1d3e86c571ae12e37b29d1b2d2710a16c83a6ed083ab1324f8bada9`.

```bash
python -m devtools.benchlab.direct_escape "$T/direct.json.gz"
python -m pytest --receptor=llm tests/test_direct_escape.py tests/test_lattice_exposure.py
```

The joint run covered both new studies, the U and bend sections,
terminal ownership, route enclosure, both square-window checks,
lattice exposure, reading Topography and the reporting protocol.
All 118 tests passed in 94.95 s with one idle-priority CPU and
344,332 KiB peak RSS. Repository Ruff checks, focused mypy on seven
files and both offline indexes passed. Full-suite, distribution,
platform and remote CI checks remain on the [normal checkpoint
route](../forgejo_receiving_2026_11_20.md).
