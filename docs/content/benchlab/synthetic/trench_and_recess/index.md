# An open trench with a terminal recess

A probe can leave an open trench almost anywhere along its central
course. What happens if it continues under a roof at one end?
**That last stretch has a single way out.** A larger probe can
still fit inside the recess after it loses access to the trench.

What changes if the same recess opens into the side of the trench?
Compare [the straight route and the turn](lateral.md).
Then [enlarge the interior](larger_terminal.md) while keeping the
original entrance fixed. Finally, [put a recess at each end](paired.md).
Both can lose access through separate entrances while the trench
keeps a single exterior opening.

```{toctree}
:hidden:

lateral
larger_terminal
paired
irregular_transfer
```

```{figure} terminal.png
:alt: A side view and a transverse section show one connected region at 0.9375 angstrom. At 1.25 angstrom the central passage closes, leaving an isolated recess on the right.

Green shows center positions connected to the exterior. Orange
shows enclosed center positions. The three arrows reach the same
opening. Each right-hand panel magnifies a 1.25 Å square in the
plane marked by the dashed line. The cross marks exact contact,
which the strict calculation excludes.
```

## Follow the same two positions

We held the atoms fixed. The trench station is at $(0,0,-1.25)$ Å
and the recess center is at $(13.75,0,-3.75)$ Å. Both fit at every
tested radius. Each row describes a new calculation. We located
the points again on each capture to establish which feature owns them.

| Probe radius (Å) | Trench station | Recess center | Open volume (Å³) | Enclosed volume (Å³) |
| ---: | --- | --- | ---: | ---: |
| 0.9375 | `POC-1` | `POC-1` | 383.471 | 0 |
| 1.09375 | `POC-1` | `POC-1` | 326.680 | 0 |
| 1.25 | `POC-1` | `VOI-1` | 229.557 | 48.043 |
| 1.328125 | `POC-1` | `VOI-1` | 213.608 | 41.872 |

Volumes count possible probe **center** positions inside the atomic
center hull. At 1.25 Å the center fits on either side of the neck,
just 0.625 Å from the central plane. One of those points reaches
the exterior and the other is trapped. At 1.328125 Å neither point
fits, yet both larger regions survive.

Every capture has one `Mouth`, `MOU-1`, on the upper surface. The neck
is an internal passage. `Pocket` is the current
[topological family](../../../dfnd/classification.md#morphological-refinement)
of the open region. Its name alone cannot tell us whether to describe
the whole shape as a groove with a covered end or a pocket approached
through a groove. The capture contains no separate groove or
subpocket record.

## Which cut defines the entrance?

For a probe that can pass, block just the connected patch through
the missing row at one of three positions. In all six trials the
trench keeps the original opening and the recess loses **every**
route to it. Compare the [two depressions with a bypass](../surface_depressions_with_interior_bypass/pass_restrictions.md),
where a split can leave an exit on each side.

| Probe (Å) | Cut at $x$ (Å) | Free area (Å²) | Trench volume (Å³) | Recess volume (Å³) | Recess wall (Å²) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.9375 | 9.375 | 0.702 | 302.863 | 80.608 | 129.192 |
| 0.9375 | 10 | 0.412 | 303.177 | 80.295 | 127.273 |
| 0.9375 | 10.625 | 0.702 | 303.490 | 79.981 | 125.354 |
| 1.09375 | 9.375 | 0.242 | 264.113 | 62.567 | 103.256 |
| 1.09375 | 10 | 0.100 | 264.202 | 62.478 | 102.278 |
| 1.09375 | 10.625 | 0.242 | 264.291 | 62.389 | 101.301 |

Connectivity admits all three cuts. **The central cut has the
smallest free area.** Moving the cut changes the assigned volumes
and wall areas. The two volumes account for the entire open region
before rounding. The artificial cap contributes no curved wall area.

The trench has 61 atoms with wall patches of positive area and the
recess has 32. Four contribute to both sides, giving 89 distinct
atoms. Only these four redistribute wall area when the cut moves.
Even after closure, the two separate regions still share the same
four wall atoms. Their indices are 124, 127, 128 and 131 in this
model. For a local composition analysis, keep each atom's area on
the selected side. Counting shared atoms twice would overstate the
size of the combined set.

## Inspect the result in Topography

Given the strict `topography` at 0.9375 Å, locate the recess center,
close the internal passage and read the wall atoms on the far side.
Coordinates in this example are in nm. The far slab extends from
the neck to the end of the hull.

```python
from topomt import pyunitwizard as puw

center = puw.quantity([1.375, 0, -0.375], 'nm')
neck = puw.quantity([1, 0, -0.25], 'nm')
end = puw.quantity([1.75, 0, 0], 'nm')
normal = (1, 0, 0)

profile = topography.get_probe_access_profile(center)
interior_id = profile['samples'][0]['feature_id']
cut = topography.get_feature_section_partition(
    interior_id, neck, normal, include_portal_area=True, include_volumes=True
)
exits = [part['opening_ids'] for part in cut['remaining_components']]
slab = topography.get_feature_section_access(
    interior_id, center, normal, slab_limits=(neck, end), include_boundary=True
)
site_ids = sorted(slab['boundary']['wall']['atoms'])
```

Expect `'POC-1'`, `[[1], []]` and 32 indices, respectively. The cut
leaves the original registry intact. At 1.25 Å the neck station
itself is unavailable. The proof of closure comes from the entire
plane and the region inventory.

## Reconstruct the geometry

Use a cubic lattice of pitch $h=2.5$ Å and spheres of radius $h/2$.
Start with integer triples in $[-4,7]\times[-2,2]\times[-3,0]$,
including the endpoints. Remove the trench
$[-3,3]\times[-1,1]\times[-1,0]$, the site $(4,0,-1)$ and the
recess $[5,6]\times[-1,1]\times[-2,-1]$. Multiply each remaining
triple by $h$. Number the 185 atoms from zero in lexicographic order.

On $x=4h$ all sites except the central vacancy are present. Even
at the smallest probe, each retained site's expanded sphere covers
its nearest lattice cube. In the vacant tile, the greatest distance
to the nearest of the four neighboring centers is $h$, attained
only at the missing site. Thus the entire section closes at
$r=h/2$. Below this radius the path down from the trench station,
along the vacant row at $z=-h$ and down to the recess center has
strict clearance. The three vertical paths over $x=-2h,0,2h$ stay
open at all four radii.

For a check on the measured area, write distances in pitches.
At offset $t=x/h-4$ the four disks have squared radius
$q=(1/2+r/h)^2-t^2$. For these planes and probes all other
tiles are covered. Adjacent layers have no atom on the missing
axis and cannot narrow the central patch further. For $q<1$ one
eighth of that patch, in coordinates relative to the vacancy,
has $0\le u\le v<1-\sqrt{q-u^2}$. Its diagonal endpoint has
$u=v=w=(1-\sqrt{2q-1})/2$. Integrating all eight pieces gives

$$
A=4h^2\left[w-q\arctan\left(\frac{w}{1-w}\right)\right].
$$

For $q\ge1$ the area is zero. This check applies to the specified
neck and offsets. It does not choose an entrance for arbitrary shapes.

## Evidence and reproduction

The independent validator checked four full boxes and six clipped
boxes on the recess side. Only the original hull defines exterior
access. The validator bounded each volume to a width of at most
$10^{-9}$ nm³. A wall atom must have points strictly inside and
outside its expanded sphere within its solid nearest-site cell.
The extrema check includes new vertices where the plane cuts cell
edges. Tangency alone contributes no wall patch.

Strict Python and Rust used the same SciPy/Qhull inputs, shared-face
connectivity, positive-area dry adjacency, one worker and no size
filter. The wet and dry graphs and reported measurements agreed.
Per backend the validator checked 355 wet-node witnesses and 48
hull-patch witnesses across the four captures. All six portal areas
and both side volumes agreed with the independent bounds. Wall
atom membership was checked geometrically. For wall areas we checked
that the two parts recover each atom's full area.

| Probe (Å) | Independent geometry | DFND and public measurements |
| ---: | --- | --- |
| 0.9375 | {download}`Reference <terminal_12_reference_v1.json.gz>` | {download}`Replay <terminal_12_v1.json.gz>` |
| 1.09375 | {download}`Reference <terminal_14_reference_v1.json.gz>` | {download}`Replay <terminal_14_v1.json.gz>` |
| 1.25 | {download}`Reference <terminal_16_reference_v1.json.gz>` | {download}`Replay <terminal_16_v1.json.gz>` |
| 1.328125 | {download}`Reference <terminal_17_reference_v1.json.gz>` | {download}`Replay <terminal_17_v1.json.gz>` |

From the development checkout, use a fresh output directory `$out`
and the strict release library `$dfn_clip`. Each numerator specifies
a probe radius in units of $1/128$ nm. The replay reads the frozen
reference and the figure reads the saved measurements.

```bash
for n in 12 14 16 17; do
    python -m devtools.benchlab.terminal_reference "$n/128" "$out/ref-$n.json.gz"
    python -m devtools.benchlab.terminal_recess "$n/128" "$out/run-$n.json.gz" --rust-library "$dfn_clip"
done
python -m devtools.benchlab.plot_terminal_recess "$out/terminal.png"
```
