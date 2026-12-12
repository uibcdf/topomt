# Does the chamber end in the same place on five meshes?

A probe starts in the east arm. If we move a small sphere buried in the
**north** arm, the probe still fits in exactly the same places. Yet its
chance of reaching the center first in an equal-crossing walk can go
from **30% to 70%**. What changed?

[Explore the five meshes in Jupyter](inspect_branch_mesh.ipynb).
For local use, keep these three downloads together.

{download}`Notebook <inspect_branch_mesh.ipynb>` ·
{download}`Graphs and walks <branch_mesh_results_v1.json.gz>` ·
{download}`Independent checks <branch_mesh_checks_v1.json.gz>`

## One physical space for each probe

In the [staggered chamber](index.md), the first east span E1 is outside
the chamber and the first north span N1 is inside. The registered
windows establish those labels. We test whether two graph measurements
can recover them without seeing the window positions.

Take the tighter north model. In each of four variants, add one sphere
of radius 1/64 nm **inside** an existing sphere near one end of E1 or N1.
The distance between centers is $\sqrt{21}/64$ nm. The difference
between radii is at least $5/64$ nm. The added center lies inside
the hull and the small sphere remains buried when both spheres expand
by any common probe radius.

The [protocol](branch_mesh_protocol.md) uses two probes. At
1.337890625 Å the center, first span and second span along each arm
are separate. At 0.9375 Å the chamber has four open arms. We locate
each larger-probe region in the open graph by a free point inside its
tetrahedron. The resulting set of open nodes is its *footprint*.
The targets are the center (A) and second span (B). The candidate
is the first span. All three footprints are recomputed on every mesh.

## Two ways to assign the first span

- **Cut.** Count the fewest crossings needed to separate A from B.
  Then keep the entire first footprint with A and repeat with B.
  The cheaper side wins. Equal costs leave the assignment open.
- **Walk.** Choose each crossing with equal probability. Stop at A,
  B or the ocean. Here every start reaches a target before reaching the
  ocean. Start uniformly over nodes and again uniformly over the free
  volume in the same first-span box. Require both preparations to favor
  the same target strictly.

```{figure} branch_mesh.png
:alt: In E1 the two north edits put both first-hit probabilities on opposite sides of one half. The cheaper cut also reverses. N1 changes despite an unchanged physical window.

Each row is one triangulation. A marker right of the dashed line favors
the center. The numbers at the right of each panel give the costs of
keeping the whole span with A and B. Smaller costs favor that target.
```

The free minimum costs **two crossings in every comparison**. Requiring
the first span to stay together changes the picture.

| Buried center | E1 cut | E1 walk | N1 cut | N1 walk |
| --- | --- | --- | --- | --- |
| None | Undecided | Undecided | In | In |
| East, inner | Undecided | Out | Out | Undecided |
| East, outer | Undecided | Undecided | Out | Undecided |
| North, inner | Out | Out | Undecided | Out |
| North, outer | In | In | Undecided | In |

Neither rule places either span correctly on all five meshes. Even
agreement between the rules can be misleading. In the last row they
both place E1 inside the chamber.

## Why the east result can change

Look at the last two rows. Each E1 footprint has three nodes and three
internal crossings. In the inner variant two crossings go directly to B
and none to A. In the outer variant two go directly to A and none to B.
Five other crossings lead to intermediate nodes in each case.

A check after the experiment found eight east centers on the same
empty sphere, centered at $(3/8,0,0)$ nm with squared radius $5/64$
nm². They admit multiple Delaunay subdivisions. The two meshes use
disjoint sets of three tetrahedra for the selected E1 region. All six
tetrahedra use only these original centers. The target footprints can
also change, so the comparison does not isolate a single causal link.

The walk still assigns equal weight to crossings when we change how
it starts. Weighting starts by volume gives 32.01% and 75.16% in the
two north variants. It does not remove the sensitivity to subdivision.

## What was checked

The independent all-atom validator on the original geometry locates
377 open and 229 larger-probe wet witnesses across the five meshes.
It also checks 40 open hull patches and 25 larger-probe anchors.
Every open graph represents one connected interior and four openings.
At the larger probe there are nine sealed regions. All ten launch
volume sums agree with the independent bounds for their fixed boxes.

Direct enumeration confirms all 30 minimum costs, including ties.
These checks support the strict DFN connectivity in this experiment.
The experimental rules do not justify automatic chamber boundaries
in `Topography`. This control does not measure molecular diffusion.

Recompute the graphs from the checkout with one Python worker.
The second command checks the frozen observations in this study.

```sh
python -m devtools.benchlab.branch_mesh observations.json.gz
python -m devtools.benchlab.branch_mesh_check checks.json.gz
```

Next, [measure the space covered by the targets and the area of each passage](branch_measures.md).

```{toctree}
:hidden:

branch_mesh_protocol
inspect_branch_mesh
branch_measures
```
