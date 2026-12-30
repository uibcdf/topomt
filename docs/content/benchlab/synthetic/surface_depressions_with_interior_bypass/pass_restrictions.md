# Which passage controls access?

Close both low passes between the [two depressions](index.md).
Can the probe still cross? **Yes, if it can climb above the wall.**
Now limit the center height everywhere. At the higher of our two
limits, the probe can no longer reach the other depression after
both passes close. Yet it can still reach the ocean on its own side.

We kept the 0.9375 Å probe and both starting positions fixed. We
also repeated the experiment after [moving the northern row](wall_sweep.md).
This moves the basin minima, so the original starts now sample
slightly different positions relative to the bottoms.

```{figure} pass_restrictions.png
:alt: The two lower sectors have zero, one or two passages between them. The two upper sectors always communicate. Under the ceiling the number of accessible side windows per half is zero, one or six.

Each dot represents a connected piece of the region. To test a
height limit everywhere, keep only the shaded strip. To test a
local obstruction, remove only the affected crossing between the
left and right sides. Red arrows indicate access to the original
hull. They do not join the two sides through the ocean.
```

## Crossing and escaping are different questions

The table describes the whole volume **below the ceiling**, before
closing individual passes. Volumes refer to possible center positions
and include both sides. The last column counts separate windows onto
the original hull from one half below the ceiling.

| Floor | Ceiling (Å) | Passes below the ceiling | Center volume (Å³) | Windows per side |
| --- | ---: | --- | ---: | ---: |
| Symmetric | 2.85156 | None | 4.04578 | 0 |
| Northern row moved | 2.85156 | North | 6.29925 | 1 |
| Symmetric | 2.87109 | North and south | 4.44207 | 6 |
| Northern row moved | 2.87109 | North and south | 6.81740 | 6 |

* **No low pass.** On the symmetric floor at 2.85156 Å, blocking
  only the upper crossing keeps a vertical exit on each side.
  Imposing the same limit everywhere leaves two regions of
  2.02289 Å³ each with no route to the original hull. The ceiling
  itself is artificial. Counting it as a mouth would reverse the
  answer.
* **One low pass.** Moving the row makes the north pass necessary
  to get across under that ceiling. Closing it still leaves both
  sides open to the exterior. The upper route remains available
  in the full hull.
* **Two low passes.** At 2.87109 Å either low route suffices. They
  connect the same two pieces. Merging those two links before
  deciding which one to block would lose a valid alternative.

In the original full hull, each calculation registers one `Pocket`
and one `Mouth`. All twelve side windows at the higher limit belong
to that single physical opening. A useful test for a proposed
pocket interior is whether closing its entrance cuts off **all**
routes to the exterior. A loss of communication between two chosen
points alone cannot establish that. These virtual cuts add no
features to the registry.

The [inferred-neck study](../trench_and_recess/lateral_neck.md)
uses this geometry to test whether a candidate cut actually
isolates a pocket interior from the exterior.

## Inspect the public result

For the strict `topography` of the symmetric floor, sample the two
heights directly above the fixed starting points. The separator
cuts each horizontal layer at $x=0$. Then block the entire connected
section of that vertical plane in the original hull.

```python
from topomt import pyunitwizard as puw

def position(x, z):
    return puw.quantity([x, 0, z], 'nm')

levels = [73 / 256, 147 / 512]  # nm
layers = topography.get_feature_layer_passage(
    'POC-1',
    (0, 0, 1),
    [[position(-0.25, z), position(0.25, z)] for z in levels],
    lower_plane=position(0, 0),
    separators={'middle': (position(0, 0), (1, 0, 0))},
)
gap_counts = [len(row['separators']['middle']['gaps']) for row in layers['layers']]
cut = topography.get_feature_section_partition('POC-1', position(0, 0.375), (1, 0, 0))
exits = [part['opening_ids'] for part in cut['remaining_components']]
```

The two gap counts are `[0, 2]`. The vertical cut leaves
`[[1], [1]]`. Both sides retain opening 1. To inspect the pieces
together, the study uses the [joint partition](../../../user/reading_topography.md#what-space-do-several-sections-delimit-together)
of the vertical plane and each height. That public query blocks
whole selected patches. **BenchLab** reopens individual links from
its reported partition to test every subset.

## How the predictions were checked

The [protocol](pass_restrictions_protocol.md) specifies the permitted
crossings before the calculation. Every surviving route has a
verified path. To establish separation we checked that the entire
available divider was blocked. The finite validator independently
checked both original hulls, four capped volumes and sixteen pieces.
All sixteen DFND volume intervals overlap their reference intervals
at a width limit of $10^{-9}$ nm³. Strict Python and Rust agree
on both graphs, the original passes and the 33 restricted cases.

Of the 33 cases, 25 retain a crossing. Seven separate the two sides
while both still have an exit. Only the symmetric floor under the
lower global ceiling loses both exits. These counts enumerate the
chosen restrictions, including the cases with no links removed.

From the development checkout, set `$out` to a fresh directory and
`$dfn_clip` to the strict release library. The replay reads the
versioned reference. The plot reads the versioned results.

```bash
for name in symmetric asymmetric; do
    python -m devtools.benchlab.pass_restriction_reference "$name" "$out/$name-reference.json.gz"
    python -m devtools.benchlab.pass_restrictions "$name" "$out/$name.json.gz" --rust-library "$dfn_clip"
done
python -m devtools.benchlab.plot_pass_restrictions "$out/pass_restrictions.png"
```

| Floor | Independent geometry and volumes | Public partition and passage tests |
| --- | --- | --- |
| Symmetric | {download}`Reference <symmetric_restrictions_reference_v1.json.gz>` | {download}`15 cases <symmetric_restrictions_v1.json.gz>` |
| Northern row moved | {download}`Reference <asymmetric_restrictions_reference_v1.json.gz>` | {download}`18 cases <asymmetric_restrictions_v1.json.gz>` |

```{toctree}
:hidden:

pass_restrictions_protocol
```
