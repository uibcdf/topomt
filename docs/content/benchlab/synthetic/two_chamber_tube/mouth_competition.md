# Did a mouth close or did the channel split?

A small probe enters the tube from either end. Increase its radius until
the ends stop communicating. **Can the probe still enter both rooms?**
It might have lost an entrance while the passage between rooms remains
open. Even two disconnected rooms can leave this question unanswered.

[Explore the four tubes](inspect_mouth_competition.ipynb) or download the
{download}`notebook <inspect_mouth_competition.ipynb>`,
{download}`observations <mouth_competition_results_v1.json.gz>`,
{download}`end radii <mouth_competition_v1.json>` and
{download}`parent geometry <moving_throat_v1.json>` together.
The notebook uses Python and Matplotlib. It reconstructs the choice from
the stored graphs before inspecting any atomic radius.

## Change one end of the same tube

Start with the [early throat](moving_throat.md) and keep all 16 centers
fixed. The throat atoms have radius 3.125 Å. Vary only the radii of the
four atoms at the left entrance. The right entrance stays open over the
interval of interest. Apply the [same search](adaptive_throat.md) from
2.15 Å using only the connected groups and their mouth supports. The
[protocol](mouth_competition_protocol.md) fixes the predictions and a
separate check between samples.

Each search made 20 graph queries. At the lower endpoint a single
region still reached both mouths. At the upper endpoint the outcome
depended on which plane closed first.

| Geometry | Upper probe (Å) | Regions | Openings per region | Can the search assign sides? |
| --- | ---: | ---: | --- | --- |
| Left mouth closes first | 2.168535614 | 1 | 1 | No. Both rooms still communicate. |
| Throat closes first, wide interval | 2.178303719 | 2 | 1 and 1 | Yes. Each room retains its own entrance. |
| Simultaneous closures | 2.178303719 | 2 | 0 and 1 | No. One room is sealed. |
| Throat closes first, very narrow interval | 2.178303719 | 2 | 0 and 1 | No. The search has stepped over the interval. |

Only the second search selects a radius. Its two sides match the
construction plane for all 18 wet tetrahedra, including the four
carriers touching the mouths. Two original crossings connect the
surviving sides, between carriers 4 and 6 and between 5 and 8. No
carrier vanishes at the split. Compare the [late throat](adaptive_throat.md),
where the disappearance of one carrier leaves its side undecided.

## Two histories leave the same observations

In the last two rows **every sampled group and mouth support agrees at
all 20 radii**. At the end of bisection the interval is about
$8.20 \times 10^{-6}$ Å wide. In the fourth tube the radii that separate
the rooms while preserving both entrances span only
$2.98 \times 10^{-7}$ Å. The [magnified plot](inspect_mouth_competition.ipynb)
shows this interval in green.

How do we know it exists? The distance from a ring center to its nearest
corner is $s\sqrt{2}$ with $s=3.75$ Å. Moving away from the axis in
that plane brings the probe closer to some corner. The last free point
therefore disappears when the probe radius reaches $s\sqrt{2}-R$ for
corner atoms of radius $R$. The two thresholds coincide for equal
radii. Reducing the left atom radii by $10 \times 2^{-25}$ Å increases the
limiting entrance radius by exactly that amount.

At **2.178301 Å** in the fourth tube the independent reference and a
separate strict DFND query both find two rooms, each connected to one
entrance. This point was withheld from the search. At 2.20 Å all four
tubes have one sealed room and one open room. That later result alone
cannot tell us which closure happened first.

The [bounded second pass](closure_refinement.md) tests this distinction
with up to eight additional graph queries and two new controls.

## What was checked

The independent all-atom reference checked both endpoints and the
2.20 Å control in every model, plus the withheld probe. Across those
13 queries it located both room centers, both terminal centers and the
throat center each time. It matched all 234 wet-region witnesses and
38 hull patch witnesses to their owners. The interior checks use exact
squared distances on the supplied binary64 inputs. Printed radii are
rounded for reading.

For this search, `mouth_loss` means a mouth was missing at the upper
sample. It leaves the order of events open. More graph queries can
reveal a short interval between different thresholds. Proving that two
closures coincide needs additional evidence. These are measurements on
the strict DFN before public feature classification.

To regenerate the observations from the source checkout with one worker,
run the following command.

```sh
python -m devtools.benchlab.mouth_competition results.json.gz
```

```{toctree}
:hidden:

mouth_competition_protocol
inspect_mouth_competition
closure_refinement
```
