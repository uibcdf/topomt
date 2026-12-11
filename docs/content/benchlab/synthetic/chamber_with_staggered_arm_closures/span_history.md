# How span volume changes its attachments

The [local-window comparison](local_windows.md) leaves two plausible
cuts on the tighter north arm. This study follows the free volume
between successive candidate planes in that arm and in the east arm.
It tests whether the order of losing access to the mouth and to the
center identifies the part of a chamber beyond an internal constriction.

[Open the graphs and event intervals in Jupyter](inspect_span_history.ipynb).
The [protocol](span_history_protocol.md) fixes the five sleeves, the
eight probe radii and the sequence to test.

```{figure} span_history.png
:alt: Stacked volumes reaching the center, the mouth, both or neither at eight probe radii for the five fixed spans.

Each bar measures the same fixed sleeve for its panel. The baseline
ticks mark all eight sampled radii, including spans with zero free volume.
```

## Keep the places fixed as the probe grows

Every sleeve has a transverse half-width of 1.25 Å. At each radius
the independent volume checker resolves its clipped free components.
A representative of each component identifies its full-hull DFN
owner. All points in one clipped piece share that owner. A selected
mouth means any free opening on that arm's terminal hull face,
including openings away from the axis. Each volume is counted
once as reaching the center and the selected mouth, the center only,
the selected mouth only, or neither. Other arms can remain reachable.

At the larger probe every surviving free point already fitted at
the preceding radius. A connected piece therefore belongs to one
earlier clipped parent. Locating its representative in that parent
tracks surviving space through a change in attachments and
distinguishes that change from the disappearance of free volume.

## The same sequence occurs inside and outside the chamber

The registered sequence starts with access to the center and to
the arm's mouth. It then leaves a positive volume connected only
to the center. Finally it leaves a positive descendant that reaches
neither target.

| Fixed span | Position from center (Å) | First sampled radius with center-only volume (Å) | First sampled radius losing that center connection (Å) | Surviving child at that cut (Å³) | Inside reference chamber |
| --- | ---: | ---: | ---: | ---: | --- |
| North first | 2.5–5.0 | 1.269531 | 1.318359 | 0.208898 | Yes |
| East first | 2.5–5.0 | 1.132813 | 1.337891 | 0.128003 | No |
| East second | 5.0–7.5 | 1.132813 | 1.269531 | 0.068798 | No |

These are sampled radii. The event occurred between each listed cut
and its preceding cut. The north terminal span and the farthest
east span lack the sequence. At 1.5625 Å the first north sleeve
has no remaining free volume. The first east sleeve still contains
about 0.0000887 Å³. Those are changes in occupancy after the
earlier changes in connectivity.

The outer east restriction cuts access from the center at 1.132813 Å
while the terminal face still has an opening. About 0.364286 Å³ in
the farthest sleeve still reaches that opening. The first north
sleeve loses its mouth access at a sampled cut where the whole north
terminal face is already covered. The difference gives an observable
way to describe the two events in this model. The order of attachments
alone would include both east spans in the chamber incorrectly.

At the three independently checked cuts, the full-hull reference
and DFND agree on the access classes of all 15 clipped representatives,
the existence of the two terminal openings and the opening counts
per component.

{download}`Span volume and lineage archive <span_history_v1.json.gz>` ·
{download}`Independent full-hull checks <span_history_reference_v1.json.gz>`

Reproduce the sweep from the repository root.

```sh
python -m devtools.benchlab.span_history history.json.gz
python -m devtools.benchlab.span_history reference.json.gz --reference history.json.gz
```

A matched control should keep the terminal north opening available
after the true window closes. That would test whether the
observed distinction depends on the terminal collar or on the
location of the window. [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

```{toctree}
:hidden:

span_history_protocol
inspect_span_history
```
