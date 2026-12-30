# One exterior opening, two internal entrances

A small probe can enter this trench from above and reach a covered
recess at either end. Which end would you call the main pocket?
The model gives us a way to check the answer. Reflect it across
$x=0$ and the set of atom centers stays exactly the same.

**The two recesses have equal standing.** When the probe grows to
1.25 Å, it loses access through both necks at once. It can still
fit inside either recess. The trench keeps its original opening.

```{figure} paired.png
:alt: Four center volume balances. Equal ends flank a larger exposed middle. At 1.25 angstrom and above both ends are enclosed while the middle still reaches the exterior.

Bar widths are proportional to volume. Each bar counts all allowed
probe centers inside the atom center hull once. In the upper rows
we divided one connected region at $x=\pm 10$ Å. In the lower rows
the black marks indicate closure and the three volumes belong to
separate regions. Totals use the unrounded measurements.
```

## Which feature contains each position?

We tracked the trench station at $(0,0,-1.25)$ Å and the recess
centers at $(\pm 13.75,0,-3.75)$ Å. All three positions admit
the probe throughout the experiment. Two additional points at
$(\pm 10,0,-2.5)$ Å test the narrow passages themselves.

| Probe (Å) | Left center | Middle | Right center | At both necks | Volume per end (Å³) |
| ---: | --- | --- | --- | --- | ---: |
| 0.9375 | `POC-1` | `POC-1` | `POC-1` | Free | 80.295 |
| 1.09375 | `POC-1` | `POC-1` | `POC-1` | Free | 62.478 |
| 1.25 | `VOI-1` | `POC-1` | `VOI-2` | Contact | 48.043 |
| 1.328125 | `VOI-1` | `POC-1` | `VOI-2` | Overlap | 41.872 |

At 1.25 Å, the four expanded spheres around each neck meet at
the last available point. Strict passage requires positive clearance.
The [four-arc construction](index.md#reconstruct-the-geometry)
shows that the entire plane closes at each entrance. Checking the
two points alone would leave open the possibility of a detour.

For a strict captured `topography`, inspect the same positions in nm.
Read the identifiers on each capture before looking up a feature.

```python
from topomt import pyunitwizard as puw

sites = {
    'left': [-1.375, 0, -0.375],
    'middle': [0, 0, -0.125],
    'right': [1.375, 0, -0.375],
}
for name, xyz in sites.items():
    profile = topography.get_probe_access_profile(puw.quantity(xyz, 'nm'))
    sample = profile['samples'][0]
    print(name, sample['feature_id'], sample['access'])
```

At 0.9375 Å the three lookups return the same `Pocket`. At 1.25 Å
they return three different identifiers. Both ends now belong to
`Void` features. The one `Mouth` still belongs to the open region.
The two internal entrances never add a second mouth to the hull.

## Does each entrance control escape?

At the two smaller radii we blocked one free patch at a time.
Every cut isolated just the recess beyond it. The remainder still
contained the entire opposite recess and the original opening.
This held at three positions on each side. Each central cut had
the smallest free area among the three tested planes.

| Probe (Å) | Distance of each cut from the middle (Å) | Free area per entrance (Å²) | Each end (Å³) | Middle (Å³) |
| ---: | ---: | ---: | ---: | ---: |
| 0.9375 | 9.375 | 0.702 | 80.608 | 306.320 |
| 0.9375 | 10 | 0.412 | 80.295 | 306.947 |
| 0.9375 | 10.625 | 0.702 | 79.981 | 307.575 |
| 1.09375 | 9.375 | 0.242 | 62.567 | 266.799 |
| 1.09375 | 10 | 0.100 | 62.478 | 266.978 |
| 1.09375 | 10.625 | 0.242 | 62.389 | 267.156 |

The two one-sided measurements overlap. For example, at 0.9375 Å
each central cut assigns 80.295 Å³ to its far end. We subtract both
ends from the total of 467.537 Å³ to obtain **306.947 Å³** for the
middle. Subtracting the opposite end from either remaining portion
gives the same value within the measured bounds.

We also measured the curved wall directly between the two planes.
At each neck, four atoms line both adjacent parts. The left set
(54, 57, 58, 61) and right set (171, 174, 175, 178) are disjoint.
The middle has 61 wall atoms and each recess has 32, giving
$61+32+32-4-4=117$ distinct atoms. Reflecting their positions pairs
the measured areas on both ends. Each end also matches the [original terminal recess](index.md)
in volume and in wall area per corresponding atom. The middle and both ends together
recover each atom's wall area before the cut. These areas exclude
the artificial caps.

## What the four controls tell us

| Change | What the probe distinguishes | What remains undecided |
| --- | --- | --- |
| [Cover one end](index.md) | A local entrance can control all escape from a recess on an otherwise exposed route. | Several nearby cuts have the same escape outcome. |
| [Move it to the side](lateral.md) | The approach to the center requires a turn from either end of the course. | The turn alone cannot decide the parent shape. |
| [Enlarge the recess](larger_terminal.md) | More volume fits behind the same entrance while the old station retains its clearance. | A volume ranking alone cannot establish a principal pocket. |
| Reflect it | Two independent entrances serve equally large interiors on one open region. | Neither side has a unique claim to priority. |

These measurements distinguish the exposed course, the entrances
and the interiors. The current `Pocket` label records the opening
pattern. It does not establish which shape dominates. At the small
radii the two interior volumes describe parts selected by our cuts.
The capture registers neither a separate groove nor subpockets.
The [recess lineage study](recess_lineage.md) follows both delimited
interiors when the two entrances close.

Next, follow [one slot as it splits into six exits](../slotted_trench/index.md).
This time the internal volume stays connected while the opening
on the hull breaks apart.

## Reproduce the measurements

Start with the [terminal model](index.md) and reflect its nonnegative
half about $x=0$. The resulting 232 sites fill the box from
$(-7,-2,-3)$ to $(7,2,0)$ in lattice units apart from the trench
and the two terminal cavities. The pitch is 2.5 Å and each retained
site has radius 1.25 Å. Atom indices start at zero in increasing
$(x,y,z)$ order.

The independent validator certifies the entire box. At an open cut
the distal box agrees exactly with the corresponding terminal box
directly on the right and by reflection on the left. We checked
its bounds, sites and radii before reusing its volume.
We matched physical positions and atom indices under reflection.
Delaunay cells may differ between the two halves.

Each replay compares strict Python and Rust using SciPy/Qhull,
shared faces, positive-area dry adjacency, one worker and zero size
filter. The files include wet and dry records, the registered
features, probe locations, route capacities and the partitions.
Both backends agreed at all four radii. Each checked 529 wet node
witnesses and 48 hull face witnesses against the reference.

| Probe (Å) | Independent geometry | DFND and Topography |
| ---: | --- | --- |
| 0.9375 | {download}`Reference <paired_12_reference_v1.json.gz>` | {download}`Replay <paired_12_v1.json.gz>` |
| 1.09375 | {download}`Reference <paired_14_reference_v1.json.gz>` | {download}`Replay <paired_14_v1.json.gz>` |
| 1.25 | {download}`Reference <paired_16_reference_v1.json.gz>` | {download}`Replay <paired_16_v1.json.gz>` |
| 1.328125 | {download}`Reference <paired_17_reference_v1.json.gz>` | {download}`Replay <paired_17_v1.json.gz>` |

Use a new directory `$out` and the strict release library `$dfn_clip`
from the development checkout. The comparisons read the frozen
references. The figure reads the verified replays.

```bash
python -m devtools.benchlab.paired_recess_reference 12/128 "$out/ref-12.json.gz"
for n in 14 16 17; do
    python -m devtools.benchlab.paired_recess_reference "$n/128" "$out/ref-$n.json.gz" \
        --previous "$out/ref-12.json.gz"
done
for n in 12 14 16 17; do
    python -m devtools.benchlab.paired_recess "$n/128" "$out/run-$n.json.gz" \
        --rust-library "$dfn_clip"
done
python -m devtools.benchlab.plot_paired_recess "$out/paired.png"
```
