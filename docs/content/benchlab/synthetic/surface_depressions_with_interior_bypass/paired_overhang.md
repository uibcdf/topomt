# Two separating walls with equal support

We place two copies of the [displaced overhang column](displaced_separator.md)
at −2.5 Å and +2.5 Å. They sit in series between the outer witnesses.
A third witness lies between the columns. The detector receives the
outer pair and the height range.

The search verifies both walls among 33 proposals and returns them
as tied. Each contains a northern passage that opens and then closes,
followed by a southern opening. The same approximately 0.110076 Å
closure interval applies to both. The independent sphere-section
calculation gives their three transition heights.

| Event on both walls | Height (Å) |
| --- | ---: |
| The northern passage opens | 2.948523 |
| The overhang closes the last northern gap | 2.964430 |
| The southern passage opens | 3.074506 |

The center witness distinguishes the regions on either side of each
wall. The exact power-cell checks agree with DFND in all five slabs.

| Height (Å) | Regions occupied by the three witnesses |
| ---: | ---: |
| 2.812500 | 3 |
| 2.958984 | 1 |
| 3.046875 | 3 |
| 3.085938 | 1 |
| 3.105469 | 1 |

At 3.046875 Å the two walls divide the horizontal section into three
regions at the witnesses. The volume below that height connects
all three through the lower northern openings. The two physical
walls therefore support two equally ranked cuts through a single
connected volume. The Python and Rust clipping runs agree.

{download}`Input settings <paired_overhang_input_v1.json>` ·
{download}`Independent reference <paired_overhang_reference_v1.json.gz>` ·
{download}`Recorded observations <paired_overhang_observations_v1.json.gz>` ·
[Study protocol](paired_overhang_protocol.md).

```{toctree}
:hidden:

paired_overhang_protocol
```
