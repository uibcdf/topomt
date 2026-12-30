# Follow the two runs through connected pieces

The [projected bands](coverage.md) reach more of the pocket than
the measured course. One of them even reaches the far end of the
other arm. Here we follow the course through the connected free
pieces of the same plane arrangement. The observation at each
station belongs to the original pocket at 1.25 Å.

```{figure} connected_sections.png
:alt: Two equal top views of the bent trench. The same pink cleft and green groove runs cross a dotted four-plane arrangement on the left and two additional transverse cuts on the right. Rings mark crossings through verified planar openings.

The rings mark the planar openings actually crossed by each
observed run. The added cuts pass through the middle of each
run's longitudinal span. The gap between the colored paths
contains the unresolved transition around the bend.
```

## Find the opening crossed by the route

Cut the original polyline wherever it meets a plane. The centre of
each resulting interval identifies a connected piece on that side
of the plane. For a change of piece, the exact crossing point must
lie on a connected free patch joining those same two pieces. An
all-atom clearance check verifies the original path. The comparison
allocates pieces visited by positive-length intervals.

Parts and portals come from the same strict kernel used by the
public partition query. This BenchLab experiment also reads the
internal clipped geometry to locate those intervals and crossings.
The registered pocket, its mouth and the original wet and dry
graphs keep their captured identities.

## Check which space follows the observed course

In the four-plane layout the cleft run visits two pieces and crosses
one portal. The groove run stays inside a single piece. Its projected
band had included **19.17 Å³** at the far end of the narrow arm.
The observed groove course never enters that sector, so that volume
stays outside the groove chain.

The two clear reference prisms let us check the opposite error
of losing known good support. A prism clipped at the same planes
is wholly free and convex within each sector. One interior witness
therefore identifies the owner of the whole subprism. In the
four-plane layout the cleft chain recovers its entire prism and the
groove chain recovers 86.67% of its prism. The missing end of the
groove prism extends beyond the measured course.

### Does the allocation survive the extra cuts?

Both layouts recover the original total and the nine coarse sector
volumes, with the same opening incidence. The new subdivisions
change which connected parts the cleft path actually visits.

| Layout | Cleft chain (% of parent) | Groove chain (% of parent) | Outside both (%) | Cleft prism recovered (%) | Groove prism recovered (%) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Four planes | 21.02 | 55.84 | 23.14 | 100.00 | 86.67 |
| Six planes | 17.63 | 55.84 | 26.52 | 90.74 | 86.67 |

The six-plane layout witnesses two cleft transitions and one groove
transition. The groove keeps the same volume and the far end of the
narrow arm remains outside it. The two chains share no parts in
either arrangement.

The cleft path briefly visits the upper side of the narrow arm near
its start, then drops below the first groove plane. Adding the
transverse cleft plane splits that upper strip into two pieces.
The route visits the first piece. The second piece contains some
of the independently clear cleft prism, even though the route
never visits it. The missed subprism extends over one third of
the original strip length and five eighteenths of its width.
Its volume is therefore $5/54$ of the prism. This explains the
fall from 100% to 90.74% with no change to the atoms or probe.
The missed part still connects to the measured cleft course in
every transverse plane across that subprism. A strictly clear
box extends from the missed volume to the measured line at
$y=0$. Checking the box against all atoms supplies independent
evidence that this loss comes from the selection rule.

A chain of witnessed crossings gives a useful limit on what an
observed course reaches. The cleft example also tests what that
chain leaves behind. The next comparison will check whether a
finite sequence of connected cross sections can recover the
clear strip across such a cut while excluding the other arm.
The [transverse-section comparison](transverse_support.md) tests
that continuation at two sets of stations within each interval.

## Reproduce the comparison

Use the strict Python backend with one worker on the archived
SciPy/Qhull geometry. Both receipts include the exact crossing
witnesses, plane definitions, traversed pieces and volume balance.
Compare the coarse sector volumes with the original public
coverage receipt. Each refined sector can be grouped by the
original four plane signs.

- {download}`Four planes <sections_coarse_v1.json.gz>`
- {download}`Six planes <sections_refined_v1.json.gz>`

```bash
python -m devtools.benchlab.bent_trench_sections "$out/sections_coarse_v1.json.gz"
python -m devtools.benchlab.bent_trench_sections "$out/sections_refined_v1.json.gz" --refined
python -m devtools.benchlab.plot_bent_trench_sections \
    "$out/sections_coarse_v1.json.gz" "$out/sections_refined_v1.json.gz" "$out/connected_sections.png"
```

```{toctree}
:hidden:

transverse_support
```
