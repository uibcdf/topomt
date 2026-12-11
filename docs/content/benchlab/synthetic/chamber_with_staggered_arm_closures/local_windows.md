# Combining windows measured at different radii

A chamber can have a wide window on one arm and a narrow
internal constriction on another. The [shared-radius test](index.md)
shows that one connected component at one radius can miss the
registered chamber. This experiment selects cuts at different
radii and tests their joint attachment at the open probe. The
[protocol](local_windows_protocol.md) fixes the candidate
measurements and preference before scoring the known windows.

## Candidate measurements by arm

Each candidate has a checked communication bracket. Its lower
endpoint has a certified path between the adjacent witnesses.
At the upper endpoint the entire transverse plane is covered.
The volume columns give the connected free volumes of those
witnesses inside their own square sleeves at the upper endpoint.
They use fixed supports with a 1.25 Å transverse half-width.

The table shows the tighter model that defeats the shared-radius
criterion. The [notebook](inspect_local_windows.ipynb) contains the
candidate comparisons for both variants. The archives retain the
open areas and volumes. Radius ranges are rounded outwards. Volumes
are rounded to the displayed precision.

| Arm | Candidate position (Å) | Communication bracket (Å) | Inward volume (Å³) | Outward volume (Å³) | Relative loss of mean area at open probe |
| --- | ---: | ---: | ---: | ---: | ---: |
| East | 2.5 | 1.32809–1.32813 | 2.85041 | 0.14488 | 66.33% |
| East | 5.0 | 1.24999–1.25003 | 0.34552 | 0.09217 | 45.29% |
| East | 7.5 | 1.09374–1.09378 | 0.51449 | 0.51449 | — |
| West | 2.5 | 1.24999–1.25003 | 3.15803 | 0.22358 | 68.81% |
| West | 5.0 | 1.24999–1.25003 | 0.22358 | 0.22358 | — |
| North | 2.5 | 1.30256–1.30260 | 3.23335 | 0.25347 | 63.21% |
| North | 5.0 | 1.24999–1.25003 | 0.45367 | 0.22358 | 30.74% |
| South | 2.5 | 1.25115–1.25120 | 3.15439 | 0.24281 | 67.68% |

A dash marks a candidate outside the local preference. For a
candidate to qualify, the witnesses must still belong to positive
free volumes after separation. At the open radius its section
must be narrower than both adjacent mean areas, and the inward
mean must exceed the outward mean. The reported loss is relative
to the inward mean. Ranking compares interval bounds and leaves
overlapping alternatives undecided.

## Checking all four branches together

The partition clips the open hull at every candidate plane. It
resolves the exact free pieces of each box and joins neighbors
through strictly free face pieces. The open decomposition binds
the original DFN region witnesses to the resulting pieces. It
cuts only passages across the proposed chamber boundary, keeping
all routes elsewhere. The interior must stay connected and each
exterior branch must use its own window and reach its own hull
mouth.

| Variant | Combinations with valid attachments | Qualified by the local tests | Preferred | Correct windows in preferred result |
| --- | ---: | ---: | ---: | ---: |
| Wider north interior | 12 | 2 | 1 | 4 of 4 |
| Tighter north interior | 12 | 4 | 1 | 3 of 4 |

The tighter model's true boundary remains among the four
qualified combinations. The preference chooses the internal
north constriction at 2.5 Å because its relative drop is 63.21%.
The true north window at 5 Å has a smaller drop of 30.74%. Both
disconnect habitable space and both give a valid four-arm
attachment in the open partition. The stronger width change
can occur inside the chamber. The combination of topology,
surviving volume and this local contrast therefore leaves an
identification problem even when the measurements are precise.

## Transfer to two connected chambers

In the reserved [two-chamber tube](../two_chamber_tube/index.md),
the same subdivision operation uses the axial minimum at 0 Å.
It starts with one open component. Removing the identified
interface leaves two regions and preserves one terminal mouth
per region. The independently checked cut near 2.1783 Å produces
the same two mouth attachments. This qualifies the partition
operation on that control. An automatic count of chambers in
general geometries remains a separate problem.

[Run the comparison in Jupyter](inspect_local_windows.ipynb).
{download}`Wider measurements and partition <local_wide_v1.json.gz>` ·
{download}`Tighter measurements and partition <local_tight_v1.json.gz>` ·
{download}`Two-chamber transfer <local_tube_v1.json.gz>` ·
{download}`Reference scores <local_window_scores_v1.json.gz>`

```sh
python -m devtools.benchlab.local_chamber_windows wide.json.gz --case wide
python -m devtools.benchlab.local_chamber_windows tight.json.gz --case tight
python -m devtools.benchlab.local_chamber_windows tube.json.gz --case tube
python -m devtools.benchlab.local_chamber_windows scores.json.gz --score wide.json.gz tight.json.gz tube.json.gz
```

The next test uses the radius history of the chamber-side
support to distinguish an internal constriction from an arm
window. It should measure whether neighboring chamber regions
remain part of a common interior even when their local access
events occur at different radii. [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

The [span history](span_history.md) measures those changes on
five fixed supports and follows each surviving piece across
the sampled radii.

```{toctree}
:hidden:

local_windows_protocol
inspect_local_windows
span_history
```
