# When does a graph midpoint find a throat?

In the [two-chamber tube](../two_chamber_tube/index.md) the two mouth
fronts meet at the narrowest ring. They do so even though the graph
offers **seven equally cheap cuts**. We can distinguish finding the
midpoint from finding a physical constriction by
[moving the throat](../two_chamber_tube/moving_throat.md).

[Inspect the measurements](inspect_graph_boundaries.ipynb) or put
both downloads in one folder.

{download}`Notebook <inspect_graph_boundaries.ipynb>` ·
{download}`Graphs and results <graph_boundaries_v1.json.gz>`

## What the three calculations see

Supply two disjoint targets A and B on the finite DFN. The graph
contains no ocean node. Each finite crossing counts once, including
each coplanar seam. Parallel crossings between the same nodes remain
separate. The calculations use neither coordinates nor volumes.

- **Flooding** asks which target can reach a node in fewer hops.
  Simultaneous arrivals leave the node undecided.
- **Minimum cuts** ask how many crossings we must remove to separate
  the two targets. Keep a node on one side only if every cheapest cut
  agrees. A maximum flow gives both extremes. In its residual network,
  nodes reachable from A have to stay with A, and nodes that can reach
  B have to stay with B. Moving either set across a minimum cut would
  leave unused capacity across that cut. The notebook checks these
  extremes by trying every removal of cost one or two.
- **Electrical potential** assigns one to A and zero to B. Each finite
  crossing has unit conductance. At every other node the potential is
  the mean of its neighbors' potentials, counting parallel crossings.
  Above one half the node favors A, below one half it favors B. These
  are also the equations for reaching A first in an equal-crossing
  walk. The two interpretations give one piece of evidence. Currents
  and resistance here are dimensionless graph quantities.

```{figure} graph_boundaries.png
:alt: Two parallel paths across the tube have identical drops of one fifth at each step. All three methods split the two surviving branches.

The top panel shows all twelve tube nodes at 2.15 Å. Horizontal
position counts hops from mouth A. Labels below give potentials.
Pale links carry zero current. The dashed line marks the known
throat after scoring. Below, each column represents one open node
of the staggered chamber, with A toward the center and B outward.
A dash indicates that the method leaves the node undecided.
```

## A symmetric tube and two asymmetric tests

The tube supplies both mouth supports directly. We used the middle
ring only after computing the three fields. The independently checked
tube has one connected region and two openings. No tetrahedron
straddles the ring. Flooding and voltage place all eight nonterminal
nodes on the expected sides. The four mouth nodes were fixed by
construction. The central cut costs two crossings, as do six other
cuts. Only the four mouth nodes keep their side under every optimum.
Each longitudinal link has a voltage drop of exactly 1/5.

For the [staggered chamber](branch_attachment.md) the two target
sets were located earlier using spatial anchors. We reused the
0.9375 Å graph, setting A to the center and B to the second span
along each tested arm. We then inspected the first span. A correct
vote points toward the known side of the **surviving branch**.
An open parent node can extend beyond that branch. The numbers
below do not measure errors in open volume.

| First span | Method | Correct | Wrong | Undecided |
| --- | --- | ---: | ---: | ---: |
| E1 outside | Each of the three | 2 | 2 | 2 |
| N1 inside | Flooding or minimum cuts | 2 | 1 | 2 |
| N1 inside | Potential | 4 | 1 | 0 |

Both terminal pairs have four minimum cuts of cost two and effective
resistance 7/4. North nodes 19 and 21 lie two hops from either end
but have potential 4/7. Node 20 favors the outer span at 2/7. The
voltages reproduce the earlier first-hit probabilities on all eleven
tested starts, where no route can escape to the ocean first. None of
the methods assigns either entire branch unanimously.

## What if a branch must stay together?

After the [registered comparison](graph_boundaries_protocol.md) we
gave the cut calculation an extra input, the first footprint itself.
Joining all of N1 to the center costs three crossings. Joining it to
the outer span costs four. E1 costs three either way. This exploratory
constraint favors the correct side for N1 and leaves E1 unresolved.
The [five-mesh control](branch_mesh.md) now tests that preference on
changed graphs with the same independently located windows. The
preference for N1 reverses in two variants.

## Cost on the captured graphs

Median milliseconds per call over 31 warm repeats on one Ixtlilton
CPU in Python 3.14. Graph construction, validation of the atomic model,
initial attribution and file access were outside the timer. The potential
calculation includes the exact rational solution and its sparse numerical
check. The cut time includes construction of the flow network.

| Graph and targets | Nodes | Flooding | Both cut extremes | Potential and currents |
| --- | ---: | ---: | ---: | ---: |
| Tube mouths | 12 | 0.016 | 0.309 | 1.23 |
| Chamber east | 72 | 0.069 | 1.118 | 7.44 |
| Chamber north | 72 | 0.081 | 1.117 | 8.01 |

These small graphs give no timing estimate for an entire protein
frame. Reproduce the study from the TopoMT source checkout.

```sh
python -m devtools.benchlab.graph_boundary_study --output boundaries.json.gz
python -m devtools.benchlab.graph_boundary_study --time
```

```{toctree}
:hidden:

graph_boundaries_protocol
inspect_graph_boundaries
branch_mesh
```
