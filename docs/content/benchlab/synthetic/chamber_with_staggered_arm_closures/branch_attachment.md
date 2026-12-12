# Which side does a branch reach first?

The [radius trees](terminal_control.md) pose a puzzle. As the probe
shrinks, the center picks up E1, a span outside the chamber, before
it picks up N1, a span inside. Could a walk on the open network
distinguish them?

**On this graph N1 favors the center under both starting rules. E1 has
no consistent preference.** The later [change of mesh](branch_mesh.md)
shows that the N1 preference can reverse. Here equal weight per starting node gives an exact tie in
E1. A uniform start in habitable space favors the center in both
spans. Using the latter rule alone would extend the chamber too far
into the east arm.

[Inspect the walks in Jupyter](inspect_branch_attachment.ipynb) or
download the three files into one folder.

{download}`Notebook <inspect_branch_attachment.ipynb>` ·
{download}`Open graphs, probabilities and volumes <branch_attachment_v1.json.gz>` ·
{download}`Independent checks and scores <branch_attachment_reference_v1.json.gz>`

## Two probes serve different purposes

1. **Choose a branch.** The larger probe separates the center, the
   first span and the next span along an arm. We identify their
   components at the origin and at 3.75 and 6.25 Å along the arm.
   For each larger-probe node we locate a free point in the same
   tetrahedron at the open probe. All the open nodes found for one
   component form its *footprint*. The three footprints are disjoint
   in every comparison here.
2. **Run the walk.** The probe radius on the graph is always
   **0.9375 Å**. Start in the first footprint. At each node give
   every free crossing one vote, counting each coplanar seam once.
   Stop on first entering the center footprint C or the next
   footprint E2 or N2, or on crossing a hull opening. No starting
   node here reaches the ocean before hitting one of the two targets.

We use the larger probe's free volume in the first fixed box,
2.5–5 Å along each arm. One preparation gives each open node
receiving positive volume the same probability of starting.
The other draws the start uniformly from this volume, giving
more weight to nodes that receive more space. The two walks
have identical transition rules.

```{figure} branch_attachment.png
:alt: East has symmetric routes to C and E2 but more starting volume on the side facing C. North has four direct crossings toward C and one toward N2.

Original geometry with branches selected at 1.337890625 Å. Each circle
is an open DFN node. White circles are visited only in transit.
Fractions give the probability of reaching C first. Decimals show
starting volume in Å³, rounded to four places. The squares collect
target nodes for display. A double crossing gives two choices.
Horizontal placement illustrates connectivity.
```

## Why the east result changes

In E1, the two sides have two direct crossings each. The network
between the absorbing targets is symmetric. Two starts have probability
11/14 of reaching C first, two have 1/2, and two have 3/14. The six
numbers average to 1/2. But each 11/14 node receives about 0.0365 Å³,
compared with 0.0147 Å³ for each 3/14 node. Volume weighting raises the
mean to **59.72%**.

In N1 there are four direct crossings toward C and one toward N2.
The five starting probabilities are 6/7, 6/7, 4/7, 4/7 and 2/7.
Their mean is **22/35**. The span favors C even though a walker at
the 2/7 node is more likely to reach N2 first.

The square sections on the open graph give a useful cross-check.
In both arms the section toward C has greater free area than the
section facing outwards. At the original geometry the inward areas
lie within 0.6468–0.6657 Å² for E1 and 0.9785–1.0043 Å² for N1.
Both outward areas lie within 0.4059–0.4202 Å². A plane can cut
through a graph node. Its area and the number of graph crossings
measure different aspects of an attachment.

## Change the geometry and the branch selection

The entries below give the probability of reaching **C first**.
The two models with the tighter interior differ only at the terminal
north face. The wider-interior control changes the two inner north
atoms. Its N1 already belongs to the center at the lower selection
radius, so we compare separate branches at the higher one.

| Geometry | Selection radius (Å) | E1 equal nodes | E1 by volume | N1 equal nodes | N1 by volume |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 1.33789 | 50.00% | 59.72% | 62.86% | 69.89% |
| Wider terminal opening | 1.33789 | 50.00% | 59.72% | 62.86% | 69.89% |
| Original | 1.35742 | 50.00% | 60.38% | 62.86% | 70.32% |
| Wider terminal opening | 1.35742 | 50.00% | 60.38% | 62.86% | 70.32% |
| Wider interior | 1.35742 | 50.00% | 60.38% | 62.86% | 73.12% |

The wider interior gives more volume to N1's two 6/7 nodes.
All five trials retain the same open crossing graph and target
sets. They test sensitivity to geometry and preparation within
one network. The [five-mesh experiment](branch_mesh.md) transfers
the same walk to different crossing graphs.

The [registered test](branch_attachment_protocol.md) requires
both preparations and all controls to agree. On this one network
it supports including N1 and leaves E1 unresolved. The relative ordering of the two
probabilities is interesting. These observations alone give no
threshold for identifying an individual chamber boundary.

## What the checks establish

The validator independently matched the partitions at all five
larger-probe cuts, including 265 regional witness assignments and
25 anchor assignments across the cuts. All ten fixed-box integrals
agree with the sums of their starting volumes. The comparison
checks the totals. Each large-probe carrier had one free region.
At the open probe, one tetrahedron contained three regions, which
retained their separate identities.

We solved the first-passage equations with rational arithmetic and
checked the probabilities against a sparse numerical solve. The
notebook verifies the local equations directly from the archived
crossings. The probabilities describe the specified graph walk.
The geometric validator supplies no evidence of physical diffusion
rates or molecular binding.

```sh
python -m devtools.benchlab.branch_attachment observations.json.gz
python -m devtools.benchlab.branch_attachment checks.json.gz --reference observations.json.gz
```

The [graph comparison](graph_boundaries.md) tests whether distances,
minimum cuts and electrical currents can place these same branches.

[Next experiments and interpretation in TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

```{toctree}
:hidden:

branch_attachment_protocol
inspect_branch_attachment
graph_boundaries
```
