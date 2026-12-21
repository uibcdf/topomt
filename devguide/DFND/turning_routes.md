# Follow clear routes through curved channel arms

21 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[BenchLab results](../../docs/content/benchlab/synthetic/unequal_arm_junction/turning_routes.md) ·
[Registered protocol](../../docs/content/benchlab/synthetic/unequal_arm_junction/turning_routes_protocol.md).

The [localizer](../../devtools/benchlab/turning_routes.py) starts from an
existing three-mouth channel. It adds positive-clearance native clipped
power-cell vertices to the DFN region and patch witnesses. Graph edges
follow clear native power edges and add clear straight chords, with
the additional chord length capped at three or six probe radii.
Interior vertices lie strictly inside the hull. Each original mouth
seed is an endpoint, and a search cannot continue through another
mouth. Every edge passes an all-atom segment check with the captured
atomic and probe radii.

At each common interior vertex, measure how much longer the graph
route via that vertex would take for each mouth pair, compared with
the graph's shortest route between the pair. Minimize the largest
difference. Use the sum of the distances to the mouths as a secondary
criterion, then retain ties. Graph edge weights round up at a step of
`2**-36 nm`. Route reporting independently checks complete segments
and encloses the polyline length and clearance. The reference paths,
junction coordinates and voxel enter only after the proposals are
recorded. The full-hull checker verifies the parent memberships and
matches the seeds to their original physical mouths.

Start separately at each proposed center and follow its three
polylines toward the mouths. Place the transverse planes at 0.9375 Å
or 2.8125 Å of arc length. Each uses the secant of the route segment at
that position. The two offsets give four candidates across the two
chord budgets. Check the actual partitions in a shared arrangement
using separate rational sector reconstruction. A retained piece
separates the three original arms with direct terminal incidence
and contains the proposed center and the independent origin on these
controls. Quantify agreement by the intersection of the admitted
pieces and the difference between their union and intersection.
The larger-probe replay recomputes routes and sections and also
reapplies the previously admitted physical planes at their original
positions. Its volume comparison uses the same fixed selection and
requires a unique admitted piece containing the reference at both
radii.

## Results and consequences

Both doglegs recover the same construction-voxel interior at both
chord budgets. The coordinate error is 0.721688 Å in the three
lattice captures. The straight segment to the curved outlet fails
clearance in each capture even though the full route passes. At
1.09375 Å the chosen west route increases from 10.255233 Å to
10.543137 Å and has a turn of at least 30 degrees. Its positive
clearance margin decreases from 0.048568 Å to 0.027958 Å. The raw
records retain the three polylines, their segment clearance decisions,
the route capacities and the limiting atoms.

The Y at 2.35 Å offers 258 vertices and 11,843 to 17,608 clear
edges. Both budgets select a point 3.221649 Å from the independent
origin, outside the registered 2.5 Å budget. The deeper wall-centered
fit was 0.143836 Å away, and the previous graph-only minimum-total-hop
witness was 4.444733 Å away. The route objective minimizes detour
on a discrete visibility graph with one seed per mouth. Successful
access and stable position under both chord caps are insufficient
evidence of accurate localization. The two-mouth bend gives the
required abstention.

| Cut sets | Common volume (Å³) | Disputed volume (Å³) | Union volume (Å³) |
| --- | ---: | ---: | ---: |
| Nominal west, fresh | 4.670420 | 4.722798 | 9.393218 |
| Nominal north, fresh | 4.637769 | 6.162643 | 10.800412 |
| Larger west, fresh | 2.815828 | 1.727378 | 4.543206 |
| Larger west, fixed | 2.813735 | 0.128787 | 2.942522 |

The nominal west near cuts give 4.686037 and 4.931168 Å³.
At 1.09375 Å the same planes delimit 2.815828 and 2.940428 Å³.
Both nominal far sets lose their selected west-arm patch at the
larger radius. Recomputed cuts give two admitted extents with the
same original mouths, and both chord scales give the same sections
at each offset in this replay. Compare like-for-like fixed planes
when attributing a volume change to the radius. Fresh extents
also account for new route stations.

The next qualification can use the corridor fit as a physical
localization control and evaluate short clear paths against support
from neighboring wall-centered sections. A return arm or a blind
branch should be reserved for this comparison. Confirm distinct
central supports with same-parent containment and a repeatable
boundary criterion before registering any subordinate feature
under #37 and #38. This study is an experimental BenchLab operator.

## Replay and shared data

Use `MolI_dev@3.14` with SciPy/Qhull. The strict Python and Rust
captures produced byte-identical outputs on all five inputs. Both
use the same SciPy substrate, and the two captures feed the same
experimental Python geometry. The Rust companion used here has
SHA-256 `277930f7bfd12d4255ca863c30c0a73b752702615ed99e9d45ec64631c075c83`.
The lattice roadmaps took about 1–2 s including capture. Full initial
west and north replays took about 20–21 s with existing certificates.
The larger-probe replay took 18–20 s including the fixed cuts.
The Y took 24–25 s, including 18–19 s for capture and routing, with
peak RSS of 311,000 KiB. The bend replay took about 9 s. New full-hull
certificates took 42–44 s each. These are single-worker timings on
Ixtlilton.

```bash
D=/fast_data_2/MolI/topomt/local_data/benchlab
python -m devtools.benchlab.turning_routes_study dogleg dogleg.json.gz \
    --certificate "$D/corridor-core-2026-12-21/dogleg.certificate.json"
python -m devtools.benchlab.turning_routes_study dogleg_larger dogleg_larger.json.gz \
    --certificate "$D/turning-routes-2026-12-21/dogleg_larger.proof.json" \
    --fixed dogleg.json.gz
python -m devtools.benchlab.turning_routes_study north_dogleg north_dogleg.json.gz \
    --certificate "$D/turning-routes-2026-12-21/north_dogleg.proof.json"
python -m devtools.benchlab.turning_routes_study y235 y235.json.gz \
    --certificate "$D/boundary-alternatives-2026-12-21/branched_tube_y_2_35_certificate.json"
python -m devtools.benchlab.turning_routes_study bend bend.json.gz \
    --certificate "$D/terminal-incidence-2026-12-21/bend.proof.json"
```

Add `--backend rust` with a locally available clipping companion.
Omit `--certificate` to rebuild and check the corresponding full-hull
certificate from the included construction. The larger-probe replay
requires an original west replay. Its file digest is part of the
larger-probe evidence.

TopoMT maintains the following certificates for #179 in
`/fast_data_2/MolI/topomt/local_data/benchlab/turning-routes-2026-12-21/`
with `moli-users` group access. Reassess retention at the next
junction qualification.

| File | File SHA-256 | Checked certificate SHA-256 |
| --- | --- | --- |
| `dogleg_larger.proof.json` | `88305658884ddf9cd9a83a081d9b440802d02ba8df0a3b4e8b509f2bc2ba9894` | `96a2d1eba639740282b97049cdc251be71dfb8b3ac5c25eed084104bd61034fe` |
| `north_dogleg.proof.json` | `845c31412498b813ca516efe120eda3e3049fc7d6dbd2d8a9f75fa51fb31f431` | `5529230bc72305f86d71b1c1993423aeb641c0b4c7146c95713b140eec7a2d3c` |

| Replay | SHA-256 |
| --- | --- |
| [West dogleg](../../docs/content/benchlab/synthetic/unequal_arm_junction/turning_routes_west_v1.json.gz) | `111779fe08f436eed784c158b9378134959de13dd145d1cfbd0d827d007b8c77` |
| [Larger west dogleg](../../docs/content/benchlab/synthetic/unequal_arm_junction/turning_routes_west_larger_v1.json.gz) | `580e3fdc08a899735e0e70230351a0bc76c224ee9e8b754068d772a1d1a71024` |
| [North dogleg](../../docs/content/benchlab/synthetic/unequal_arm_junction/turning_routes_north_v1.json.gz) | `d0403826a175640dceebcd80277e24dd5d505e99de4c96e73055d861a8817dae` |
| [Y at 2.35 Å](../../docs/content/benchlab/synthetic/branched_tube_y/turning_routes_v1.json.gz) | `ffbd2730392ba0ff9965578acdce5bfc74170f0c6e761f50dcbd5fa227d6aa15` |
| [Matched bend](../../docs/content/benchlab/synthetic/matched_lattice_bend/turning_routes_v1.json.gz) | `9a3c6a6658cc256b1117f479f55292b8c3e8fa68018be3879048fa4af99b5d47` |

The 32 selected tests cover turning routes, the physical corridor
and direct terminal checks, competing boundaries, joint partitions,
the unequal-arm fixtures and the report lifecycle. The complete
repository suite and Python-version matrix remain in the regular
validation checkpoint. Scientific qualification of the junction
operator remains under #179.
