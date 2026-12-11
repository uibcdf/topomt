# One graph, two different throats

In the [symmetric tube](index.md), the midpoint and the throat
coincide. What happens when we move the constriction?

Keep 16 atom centers fixed in four square rings. Give the largest
radii to the ring at −2.5 Å in the **early** model and +2.5 Å in the
**late** model, measured along the tube from left to right. At
2.15 Å the two models give **identical crossing graphs and mouth
supports**. Six of the eighteen nodes belong on opposite sides of
the throat in the two models.

[Inspect the control](inspect_moving_throat.ipynb) or download these
three files into the same directory.

{download}`Notebook <inspect_moving_throat.ipynb>` ·
{download}`Atomic models <moving_throat_v1.json>` ·
{download}`Graphs, checks and results <moving_throat_results_v1.json.gz>`

```{figure} moving_throat.png
:alt: The limiting clearance moves from minus 2.5 to plus 2.5 angstroms. Two probe sizes recover the reference sides except for node 15 in the late model.

The gray band lies between the two probe radii. Each column below
represents the same tetrahedron in both tubes. A and B are the left
and right mouth sides. Dashes indicate unresolved assignments. The
first three rows apply unchanged to both models. Columns 6 through
11 change sides in the two reference rows.
```

## Why the second probe helps

The large ring passes probes smaller than about 2.1783 Å. The three
other rings remain open up to about 2.8033 Å. The
[registered construction](moving_throat_protocol.md) gives the
geometric argument. At 2.20 Å the large ring separates the two
chambers, each with its own mouth. The independent all-atom validator
and the strict Python DFN agree on the 71 regional witness assignments
and the opening counts across all four combinations of model and probe.

For this pair there is at most one wet node per tetrahedron. On the
same mesh a larger-probe region must therefore lie inside its unique
open parent. We match carriers by their four source atom IDs, align
the mouths by shared carriers and label each surviving node by the
mouth it can still reach. This procedure reads two graphs. The
coordinates enter their construction and the independent reference
check. We withhold the ring locations from the assignment step.
A split tetrahedron would need a more detailed containment check.

## Where the one-probe rules fail

All three [graph calculations](../chamber_with_staggered_arm_closures/graph_boundaries.md)
receive identical input at the open radius. Any deterministic rule
that assigns a single side to each node from this input must make
at least six errors across the pair. An algorithm can also report
uncertainty. Each row below includes the four fixed mouth nodes in
each model, so 28 of the 36 assignments concern nonterminal nodes.

| Assignment over both models | Correct | Wrong | Undecided |
| --- | ---: | ---: | ---: |
| Nearest mouth by hops | 29 | 5 | 2 |
| Side shared by all minimum cuts | 8 | 0 | 28 |
| Higher first-hit probability | 30 | 6 | 0 |
| Component at the larger probe | 35 | 0 | 1 |

In the early model the two surviving sides meet across links 4–6
and 5–8 at the open radius. In the late model we recover 10–12.
The other link, 11–15, ends in a node with no wet descendant.
An additional all-atom check restricted to tetrahedron (9, 10, 11, 15)
found one free region at 2.15 Å and none at 2.20 Å. Its open
assignment remains unresolved.

The [automatic probe search](adaptive_throat.md) follows the mouths
to their first separation and tests a longer tube. It also explains
why a smaller probe step cannot rescue node 15.

This experiment supplies the larger radius in advance. For a general
system we still need to find the useful probe interval automatically
and track carriers that split or lose occupancy. These results remain
a BenchLab study under [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179).

```sh
python -m devtools.benchlab.moving_throat results.json.gz
```

```{toctree}
:hidden:

moving_throat_protocol
inspect_moving_throat
adaptive_throat
```
