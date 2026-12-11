# When is one more graph worth computing?

The [first search](mouth_competition.md) could miss a short interval
where the probe reaches each room through its own mouth. Can we recover
that interval using only the changes in connectivity?

[Change the query budget in the notebook](inspect_closure_refinement.ipynb).
To run it locally, place the {download}`notebook <inspect_closure_refinement.ipynb>`
and {download}`saved graphs and checks <closure_refinement_results_v1.json.gz>`
together. The Python standard library is sufficient.

## Spend queries where the order is unclear

For each connected region, count how many original mouths still reach
it. A list of `[2]` means that both mouths reach the same region.
A list of `[0, 1]` means that one room is sealed and the other still
has an entrance. If the observations jump from the first list to the
second, the order of closure is unclear.

Ask for a graph at the midpoint of that interval. A result of `[1, 1]`
shows the rooms already separated while both mouths were open. A
result of `[1]` shows a connected interior after one mouth disappeared.
Otherwise narrow the interval and try again, up to eight times.
The [protocol](closure_refinement_protocol.md) also requires the
surviving mouth to retain its original identity. The search sees
group memberships and mouth supports. The coordinates enter DFN
construction and the independent check.

## What the second pass found

Only the radii of four atoms at the left end of the [early tube](moving_throat.md)
change. Each row starts with 20 queries. The offset is the left atom
radius minus the throat atom radius. A positive offset makes it harder
to fit through the left entrance.

| Control | Offset (nm) | Extra queries | Observation |
| --- | ---: | ---: | --- |
| Wide gap, mouth first | +2⁻¹⁰ | 0 | First search already observed one connected room with one opening |
| Wide gap, throat first | −2⁻¹⁰ | 0 | First search already selected a split |
| Narrow gap, throat first | −2⁻²⁵ | 4 | Two rooms, one mouth each |
| Reverse order, new control | +2⁻²⁵ | 3 | One connected region, one mouth |
| Simultaneous closures | 0 | 8 | Order unresolved |
| Smaller gap, new control | −2⁻³⁴ | 8 | Order unresolved |

The narrow gap was found at **2.17830115557 Å**. The search observed
`[2]`, `[0, 1]`, `[2]`, then `[1, 1]`. The selected graph places all
18 wet carriers on their expected sides, including four at the mouths.
The two crossings between sides join carriers 4 and 6, and 5 and 8.
The reverse control gave `[2]`, `[0, 1]`, then `[1]`. Its surviving
entrance still led to both room centers. No side assignment was made.

**An exhausted budget cannot establish simultaneity.** In the last two
rows the groups and their mouth supports agree at all 28 radii. The
independent midpoint check inside the smallest nonzero gap nevertheless
finds two regions with one opening each. The gap is a numerical test
of this explicit ball geometry. Experimental atomic coordinates need
their own uncertainty assessment.

## Independent verification

All original queries and decisions for the four earlier controls were
reproduced. After freezing each new decision, the all-atom checker
verified both final bounds and a separately chosen point inside each
nonzero gap. Across 17 checks the native and independent results agree
on the owners of 306 wet witnesses and 56 hull patch witnesses. Exact
squared distances bracket the first event in each model. The initial
two-mouth assignment still assumes at most one wet region per tetrahedron.
[Follow a split inside a tetrahedron](../separated_gates/region_transfer.md)
to see why the restriction matters.
Then [change the mesh of this tube](buried_split.md) to try the search
with two distinct wet regions in the same tetrahedron.

From the checkout, regenerate the archive with one Python worker.

```sh
python -m devtools.benchlab.closure_refinement_study results.json.gz
```

```{toctree}
:hidden:

closure_refinement_protocol
inspect_closure_refinement
buried_split
```
