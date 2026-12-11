# How can we choose the second probe?

At 2.15 Å, the [two four-ring tubes](moving_throat.md) have identical
crossing graphs. A probe of 2.20 Å separates the chambers in both.
**How would we find a useful radius without knowing the throat size?**
The longer tube below tests this question. At 2.20 Å its two mouths
still communicate.

[Replay the search](inspect_adaptive_throat.ipynb) or place the two
downloads together. The notebook reconstructs every decision from the
recorded components and mouth supports before inspecting the geometry.

{download}`Notebook <inspect_adaptive_throat.ipynb>` ·
{download}`Queries and checks <adaptive_throat_results_v1.json.gz>`

## Follow the two mouths

1. Give each mouth the set of wet tetrahedra incident on it. As the probe
   grows on a fixed mesh, identify each surviving mouth by containment
   of its support in one original set. These two sets are disjoint.
2. Double the starting radius until the two ends no longer communicate.
   Here the first doubling removes both mouths. It still supplies a
   useful upper bound. A smaller radius may separate the chambers
   while preserving both openings.
3. Bisect the interval. If the mouths still communicate at the
   midpoint, move the lower endpoint there. Otherwise move the
   upper endpoint there. Stop when their separation is at most $2^{-20}$ nm.
4. Use the upper endpoint only if there are two components with one
   original mouth each. Label each surviving carrier in the initial
   graph by its reachable end. Keep missing descendants undecided.

Every trial uses a fresh strict DFN query on the same mesh. Selection
uses the graph records. Atomic coordinates and radii still enter DFN
construction and independent validation. We require at most one wet
region per tetrahedron here. Ambiguous mouth identities and split
carriers require further study.

## A longer tube tests the frozen rule

The [registered transfer](adaptive_throat_protocol.md) extends the tube
from four to five equally spaced rings. It places the limiting ring at
+5 Å and reduces its atomic radius from 3.125 to 3.046875 Å. The other
radii remain 2.5 Å. As in the original tube, the limiting radius is
$3.75\sqrt{2}-R$ in Å, where $R$ is the largest atomic radius.
See the {download}`input changes <adaptive_throat_v1.json>` and
{download}`parent geometry <moving_throat_v1.json>`.

| Tube | Last connected (Å) | Selected probe (Å) | Correct | Wrong | Undecided |
| --- | ---: | ---: | ---: | ---: | ---: |
| Four rings, early | 2.178295517 | 2.178303719 | 18 | 0 | 0 |
| Four rings, late | 2.178295517 | 2.178303719 | 17 | 0 | 1 |
| Five rings | 2.256423950 | 2.256432152 | 24 | 0 | 0 |

Each interval contains the analytical threshold. The comparison uses
the exact received numbers before rounding. The independent all-atom
validator agrees on 119 regional witnesses and opening counts across
the six endpoints. Four nodes in each tube were supplied as mouth
supports. Among the other 48 assignments, 47 agree with the reference
plane and one remains undecided.

Each search used the initial graph, one doubling and 18 midpoint
queries. On one Ixtlilton CPU with the Python backend the three searches
took 0.66, 0.66 and 0.88 seconds respectively in one recorded run.
These times include the 19 additional DFN queries and exclude initial
construction, validation and the separate 2.20 Å check.

## Why node 15 cannot survive the split

In the late tube, link 10–12 joins nodes that survive on opposite sides.
Links 11–15 and 12–15 disappear with node 15. Its tetrahedron has one
free region at the lower bound and none at the upper bound, checked
independently with all atoms. The numerical intervals for local loss
and chamber separation coincide. The geometry lets us prove equality.

Write $x_0=2.5$ Å for the limiting ring position, $s=3.75$ Å for its
half-width and $L=5$ Å for the distance to the next ring. Relative
to the ring center, the four corners of tetrahedron (9, 10, 11, 15)
are $(0,-s,s)$, $(0,s,-s)$, $(0,s,s)$ and $(L,s,s)$.
For any point inside, put $t=(x-x_0)/L$. The four vertices satisfy
$y+z\ge 2st$, so their convex combinations do too.

The squared distance to the nearest of the four atomic
centers on the limiting ring therefore obeys

$$
\begin{aligned}
d^2 &= L^2t^2+(s-|y|)^2+(s-|z|)^2 \\
    &\le 2s^2+L^2t^2-s(|y|+|z|) \\
    &\le 2s^2+t(L^2t-2s^2) \le 2s^2 .
\end{aligned}
$$

Here $|y|,|z|\le s$, $0\le t\le1$ and $L^2<2s^2$.
The ring center itself lies on the edge between atoms 9 and 10 and
attains the bound. All other rings are farther away and have smaller
balls. Below the limiting probe radius, strict positive clearance
at that edge also gives a free neighborhood inside the tetrahedron.
At the threshold, contact is excluded and the bound rules out every
point in it.

**The node disappears exactly when the throat closes.** No finer probe
step can recover its side by following a surviving descendant. Its
reference side is known from the geometry. This graph rule leaves it
open. The distinction matters when reporting a channel boundary.

```sh
python -m devtools.benchlab.adaptive_throat_study results.json.gz
```

[Ongoing study in TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

```{toctree}
:hidden:

adaptive_throat_protocol
inspect_adaptive_throat
```
