# Where is the narrowest section between two equal samples?

Suppose a probe travels down the east arm. Two consecutive sections
have exactly the same free area. Is the passage equally wide all the
way between them? Both arms in the [contraction experiment](window_transition.md)
hide a narrower section between those samples.

| Distance from the core | Free area for the probe center (Å²) | How we found it |
| ---: | ---: | --- |
| 12.1875 Å | 0.4669–0.4824 | First sample |
| **12.5000 Å** | **0.4059–0.4202** | Minimum inside the interval |
| 12.8125 Å | 0.4669–0.4824 | Second sample |

The bounds here are rounded outward. The middle section has at
least 10% less free area than either sample. We used a 0.9375 Å
probe and the same 2.5 Å square at every position along the arm.

## How the interval search works

1. **Divide the path at wide sections.** Sample the supplied straight
   leg every 0.625 Å. Use a high sample or the midpoint of a high
   pair as a divider when the neighboring samples are clearly lower.
   Include the two limits of the search. This covers the entire leg
   after trimming one probe diameter at either end.
2. **Bound all sections between two positions.** Each atom expanded
   by the probe cuts out a disk in the section. Taking the largest
   disk each atom could produce anywhere in a slab gives a lower
   bound on free area. Taking the smallest gives an upper bound.
   Discard the slab if even its lower bound exceeds the upper bound
   at a section we can already evaluate. Otherwise split it and
   repeat, keeping all remaining possibilities at the depth limit.
3. **Look for a geometric proof.** Sometimes all atoms that can
   reach a slab have their centers in one plane inside the search
   interval. Their disks are largest in that plane. If one disk has
   an exposed boundary point inside the square, a patch of positive
   area becomes free as we move away from the plane. That rules out
   every other position in the slab. An exact location requires all
   competing positions in the search interval to be ruled out.

At 12.5 Å in the contracting arm, the record gives atom 109 and
the point `(12.5, −0.3125, 0) Å`. The point touches the expanded
atom and clears every other expanded atom. It witnesses the edge
of a disk. The strict free space excludes the contact point itself.

## Six arms and three sampling offsets

We repeated the search from the original grid, then shifted the
interior samples by half a step and by one third of a step. Neither
shifted grid sampled any of the original minima directly. **All 52
locations and their area bounds recurred at all three offsets.**
This gives 156 checks on six geometries. Each location is the
minimum within its search interval. A single interval could contain
additional, shallower local minima.

| Arm | Minima per search | Result at each offset |
| --- | ---: | --- |
| Single window | 10 | Selects 10 Å |
| Repeated window | 10 | Both 10 and 20 Å remain possible |
| Repeated apertures | 8 | Both 7.5 and 17.5 Å remain possible |
| Widened remote aperture | 8 | The bend still limits the volume comparison at 20 Å |
| Contracting arm | 8 | Selects 12.5 Å |
| Reopening arm | 8 | No unique selection |

We saved the locations before comparing them to the earlier
profiles. We reused the measured inward and outward volumes only
after matching the source, ordered positions and area bounds.
The six decisions agree with the earlier study. The four outlets
and competing volumes on the Channel come from the
[original partition checks](window_transition.md#how-much-space-does-the-choice-affect).

Finding a narrow section answers a local geometric question. Choosing
the boundary of a chamber is a separate decision. The two arms share
the same chamber volume and the same narrow section at 12.5 Å. Only
one keeps narrowing beyond it. Both alternatives remain available on
the parent Channel through `Topography.evaluate_feature_chamber`.

## When the answer is an interval

The [analytic controls](window_localization_protocol.md#check-against-fixed-and-analytic-controls)
test whether the search can preserve uncertainty. In one control
two disjoint disks reach their largest **combined** area halfway
between the two planes of atom centers. The exact minimum of free
area lies at 0.15625 Å. After six bisections the search retains
`[19/2048, 45/2048] nm`, about 0.093–0.220 Å. It excludes both
atom planes and retains the exact answer inside that interval.
In a second control two separate minima at −0.625 and +0.625 Å
both survive. A flat profile retains the entire interval.

The [staggered window](staggered_window.md) takes this question back
to the four-outlet Channel. Can we tell whether an arm keeps narrowing
when the search can only bound the position of a constriction?

## Reproduce the check

The [protocol](window_localization_protocol.md) fixes the path,
offsets and budgets. Run these commands from the checkout. The
first writes a new record. The second checks the frozen file digest
before reusing the earlier measurements. The tests include the
analytic controls and a check of every recorded contact point.

```sh
python -m devtools.benchlab.window_localization locations.json.gz
python -m devtools.benchlab.window_localization --replay locations.json.gz
python -m pytest --receptor=llm tests/test_window_localization.py
```

{download}`Frozen locations and point witnesses <window_localization_v1.json.gz>` ·
[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

```{toctree}
:hidden:

window_localization_protocol
staggered_window
```
