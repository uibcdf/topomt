# Geometric votes at a displaced chamber window

At a probe radius of 0.9375 Å, a small displacement of the east window
makes the [relative mouth profiles](offset_window.md#follow-the-four-mouth-component)
assign an entirely interior region to the arm. The sealed chamber at
the two larger probe radii still gives the correct starting point for
tracing its lineage. Can distances between the free region witnesses
improve the vote on the open cut?

The [registered experiment](geometric_votes_protocol.md) changes only
the votes of regions at equal hop distance from the chamber seeds and
the competing seeds. The chamber seeds come from the footprint of
the selected sealed chamber. Competing seeds come from the mouths and
the other sealed descendants of the same open component.

- **Weighted graph distance** adds the spatial distances between
  witnesses along each candidate route through the DFN. The two
  enclosing distances come from shortest paths with lower and upper
  bounds on each edge length.
- **Direct distance** compares each witness to the closest witness in
  either seed set. This calculation uses exact squared distances.

An undecided vote retains the relative-profile selection that includes
its equal votes. The spatial positions come from the DFN. The reference
box is only used to measure missed and excess volume after prediction.

## Compare against the physical reference

The new case moves the eight east window atoms 0.46875 Å south.
The verifier certifies a free path through the displaced aperture
and finds the old aperture center obstructed at 0.9375 Å. The central
box contains one free component with four windows. Its four exterior
mouths belong to the same component. The hull also contains four
separate sealed cavities, each below 0.000001 Å³. A central void remains
at 1.328125 Å and 1.40625 Å and its boundary is sealed at both cuts.

Python and Rust agree on every prediction. Both distance criteria
select the same regions in all seven cases. The table shows the
error against each case's independent reference at its open cut.
Total error is the sum of central volume missed and exterior volume
included. Values are in Å³.

| Case | Relative profile total | Geometric missed | Geometric excess | Geometric total |
| --- | ---: | ---: | ---: | ---: |
| Paired straight | 0 | 0.072198 | 0 | 0.072198 |
| Long arm | 0 | 0.072198 | 0 | 0.072198 |
| Moved neck | 0 | 0.108298 | 0 | 0.108298 |
| Near elbow | 0 | 0.072198 | 0.036099 | 0.108298 |
| Far elbow | 0 | 0.072198 | 0 | 0.072198 |
| Original north offset | 0.148340 | 0.135105 | 0.013235 | 0.148340 |
| Held-out south offset | 0.104584 | 0.096362 | 0.096362 | 0.192724 |

In the original offset, both criteria put region 4 closer to the
competing seeds. The complete region lies inside the chamber and
accounts for 0.121869 Å³ of volume. In the held-out offset, both criteria
put region 3 closer to the chamber seeds. The complete region lies in
the arm and adds 0.088139 Å³ of exterior volume. The missed volume of
0.096362 Å³ in this case is already present before the new vote and
cannot be recovered by changing its sole initial hop tie.

The registered transfer criterion fails. The closed lineage agrees
with the reference at all fourteen larger-probe cuts. The open
boundary remains unresolved. Proximity to a witness seed on either
side can misclassify an entire region, even when the distance
comparison is numerically decisive. The two offset cases give
opposite examples of that failure.

## What can whole regions recover at the south offset?

The [regional volume diagnostic](south_offset_region_limit_protocol.md)
compares every region in the four-mouth component against the
independently checked central box at 0.9375 Å. Adding **region 8** to
the relative-profile selection gives the minimum error over all
whole-region selections. The resulting 22 regions are connected.

| Selection | Central volume missed (Å³) | Exterior volume included (Å³) | Total error (Å³) |
| --- | ---: | ---: | ---: |
| Relative profile | 0.096362 | 0.008223 | 0.104584 |
| Best connected whole-region union | 0.008223 | 0.008223 | 0.016445 |

Region 8 is entirely interior and accounts for **0.088139 Å³**,
about **84%** of the relative-profile error. It takes two hops to
reach a chamber seed and one hop to reach a competing seed. The
initial comparison therefore excludes it before the tie rule is applied.

| Region | Inside (Å³) | Outside (Å³) | Choice at the minimum |
| --- | ---: | ---: | --- |
| 7, across the north face | 0.008223 | 0.079138 | Exclude |
| 8, wholly inside | 0.088139 | 0 | Include |
| 20, across the south face | 0.551672 | 0.008223 | Include |

The missed part of region 7 and the included part of region 20 account
for the entire residual. The independent check also allocates the
volumes of four regions in two split tetrahedra contained inside the
box. As in the [north offset](whole_region_limit.md), recovering one
wholly interior region yields most of the possible improvement. The
positive residual bounds the resolution of a whole-region selection
against this particular box.

{download}`South offset regional volumes and minimum <south_offset_region_limit_v1.json>`

The [probe-radius sweep](closing_connections.md) follows connections
in both displaced windows as the probe grows and tests whether their
closure order can recover the omitted interior regions.

## Reproduce the comparison

The registered fixture identifies the displaced
atom ring and the frozen calibration. The prediction archive includes
both-backend receipts, cut identities and individual votes. The
reference archive includes the checked physical inventories and
bounded volumes. Missed, excess and total error in the score archive
are exact rational intervals in nm³.

{download}`Registered input <geometric_votes_input_v1.json>` · {download}`Frozen predictions <geometric_votes_predictions_v1.json.gz>` · {download}`Held-out reference <geometric_votes_reference_v1.json.gz>` · {download}`Volume scores <geometric_votes_scores_v1.json.gz>`

```{toctree}
:hidden:

geometric_votes_protocol
south_offset_region_limit_protocol
closing_connections
```
