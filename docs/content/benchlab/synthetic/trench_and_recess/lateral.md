# Does the probe need to turn?

Move the recess from the [end of the trench](index.md) to the
middle of one bank. Keep the same ten angstroms of exposed trench
and the same size of entrance. A probe starting at either end can
still enter the recess. **It now has to change direction.**

```{figure} lateral.png
:alt: In a top view a straight path from the west end to the lateral neck is blocked. Going through the middle works. Three bars compare the fraction of the trench with a straight path to the center of the entrance.

The top view on the left shows two paths to the same point. Both
descend by 1.25 Å. On the right the green bars give the continuous
range of starting positions with a clear segment to the neck center.
Circles mark successful straight paths and crosses mark collisions
at five stations tested with `Topography`.
```

## Same volume, different approach

At each radius the two models agree within the measured bounds on
the area of the central passage and the volume beyond it. Each has
one opening to the exterior and one connected region for the probe
center. The last two columns answer a different question. From what
fraction of the exposed course can the probe reach the center of the
passage in a straight line?

| Probe (Å) | Passage area (Å²) | Recess volume (Å³) | Terminal | Lateral |
| ---: | ---: | ---: | ---: | ---: |
| 0.9375 | 0.412 | 80.295 | 100% | 57.03% |
| 1.09375 | 0.100 | 62.478 | 100% | 38.26% |

These percentages measure **length along the chosen line**. They
depend on where we start and where we aim. They give neither the
fraction of open volume nor a binding probability.

At the two ends we can say more. Even aiming off center cannot
produce a clear straight path to any point of the lateral passage.
Moving to the middle first works from either end. From the neck the
probe can continue along the vacant row and descend into the recess.

## Try the two routes

Use the lateral `topography` at 1.09375 Å. The west station and the
neck center belong to `POC-1`. Supply the coordinates in nm.

```python
from topomt import pyunitwizard as puw

west = [-0.5, 0.0, -0.125]
middle = [0.0, 0.0, -0.125]
neck = [0.0, 0.5, -0.25]
for path in ([west, neck], [west, middle, neck]):
    check = topography.get_feature_route_clearance('POC-1', puw.quantity(path, 'nm'))
    print(check['status'], check['reason'])
```

The first call prints `unavailable blocked_route` and the second
prints `measured None`. The limiting radii are about 0.544 Å and
1.175 Å respectively. The first check rejects the proposed segment.
The second supplies a path that fits, without claiming it is optimal.

## What does the feature name tell us?

At the two smaller radii `Topography` returns one `Pocket` with
one `Mouth`. The internal neck separates the covered part from the
exposed course if we block its free patch. The vertical exits at
the west, middle and east stations all reach the same mouth.

At 1.25 Å the neck closes at exact contact. An enclosed `Void`
of 48.043 Å³ remains alongside the open region of 229.557 Å³.
At 1.328125 Å those volumes are 41.872 and 213.608 Å³. Both models
follow the [same sequence](index.md#follow-the-same-two-positions).
We checked ownership anew at each radius.

A turn distinguishes these approaches even when the component count
and volumes agree. It cannot decide by itself whether the exposed
course is a groove in its own right or an approach to a principal
pocket. The current result keeps the [family name](../../../dfnd/classification.md#morphological-refinement)
and the measurements separate.
The [transverse-support comparison](lateral_support.md) tests how
far a shape measured along the trench extends before the neck closes.

## Compare the walls atom by atom

At each of three cuts the 32 atoms bounding the recess correspond
one to one after moving the block. Their individual area intervals
overlap. On the trench side both models have 61 contributing atoms
with matching total area. Only 59 occupy the same positions, and
**eight of those 59 change their wall area**. This also holds for
the two separate regions after closure. The location of the entrance
therefore matters when assigning local wall contributions.

Four lateral sites contribute to both sides (indices 96, 117, 118
and 139). Adding the two atom counts would count them twice. We used
the coordinates to match sites across models. Each model has its own
atom indices.

## Reconstruct the lateral entrance

Use the [terminal lattice convention](index.md#reconstruct-the-geometry)
with pitch $h=2.5$ Å and atom radius $h/2$. Start with the integer
sites in $[-4,4]\times[-2,5]\times[-3,0]$, including the endpoints.
Remove the same trench $[-3,3]\times[-1,1]\times[-1,0]$, the neck
$(0,2,-1)$ and the block $[-1,1]\times[3,4]\times[-2,-1]$.
There are 233 atoms. The recess center lies at $(0,3.5,-1.5)$
in pitch units. The map from the terminal recess is
$(x,y,z)\mapsto(-y,x-2,z)$ in these units. The trench stays fixed.

The exterior opening has **the same footprint** in both models.
On the common top rectangle $[-4,4]\times[-2,2]$ the border
sites are identical. Every other site in the top two layers is at
least as far from each point of that rectangle as its projection
onto the top border. Deeper sites cannot reach the top even at
the largest radius. Complete lattice planes cover the extensions
of the top and all other outer faces.

The cuts at $y/h=1.75,2,2.25$ each isolate the covered part at both
open radii. The original opening stays with the trench. The central
cut has the least free area of these three. The four neighboring
spheres give the [same area formula](index.md#reconstruct-the-geometry)
with offset $t=y/h-2$. At closure the entire central plane is
blocked. There is no alternate passage around its edges.

### Check the straight paths

In pitches let the start be $(u,0,-1/2)$ for $-2\le u\le2$ and
write $q=(1/2+r/h)^2$ for the squared exclusion radius.
All segments to the neck center together fill a triangle. Checking
the distance from every site to that triangle leaves no obstacle
for the terminal target $(4,0,-1)$. For the lateral target
$(0,2,-1)$ only $(\pm1,2,-1)$ can interfere. The smaller squared
distance from these two sites to the segment is $17/(17+4u^2)$.
Requiring this distance squared to exceed $q$ gives the fraction

$$
f = \sqrt{\frac{17(1-q)}{16q}}.
$$

For the stronger claim at the ends, consider any free target on
$y/h=2$. Its two transverse offsets from the vacancy are each
less than $1/6$ in magnitude. All other lattice tiles are covered,
and for a largest offset $m$ between $1/6$ and $1/2$ a neighboring
site is at squared distance at most $(1-m)^2+m^2\le13/18<q$.
Three quarters of the way from either end to such a target, the
squared distance to the corresponding side atom is at most
$(5/8)^2+(1/2)^2+(1/4)^2=45/64$. That lies inside even the
smaller exclusion sphere, whose squared radius is $49/64$.

## Evidence and reproduction

The independent validator checked four full boxes and six clipped
recesses before the strict DFND replay. We added the straight path
test after the terminal study and before running DFND on the lateral
model. Python and Rust used SciPy/Qhull, shared faces, positive-area
dry adjacency, one worker and no size filter. The two backends agreed
on the wet and dry graphs and the public results. Per backend the
lateral checks cover 384 node witnesses and 48 hull witnesses.
At each open radius we also tested seven complete approaches in
each model against all atom spheres.

| Probe (Å) | Independent geometry | DFND and public measurements |
| ---: | --- | --- |
| 0.9375 | {download}`Reference <lateral_12_reference_v1.json.gz>` | {download}`Replay <lateral_12_v1.json.gz>` |
| 1.09375 | {download}`Reference <lateral_14_reference_v1.json.gz>` | {download}`Replay <lateral_14_v1.json.gz>` |
| 1.25 | {download}`Reference <lateral_16_reference_v1.json.gz>` | {download}`Replay <lateral_16_v1.json.gz>` |
| 1.328125 | {download}`Reference <lateral_17_reference_v1.json.gz>` | {download}`Replay <lateral_17_v1.json.gz>` |

From the development checkout use an empty directory `$out` and
the strict release library `$dfn_clip`. The replay reads the saved
geometry. The figure uses the checked captures and the analytic
length fraction.

```bash
python -m devtools.benchlab.lateral_reference 12/128 "$out/ref-12.json.gz"
for n in 14 16 17; do
    python -m devtools.benchlab.lateral_reference "$n/128" "$out/ref-$n.json.gz" \
        --previous "$out/ref-12.json.gz"
done
for n in 12 14 16 17; do
    python -m devtools.benchlab.terminal_recess "$n/128" "$out/run-$n.json.gz" \
        --case lateral --rust-library "$dfn_clip"
done
python -m devtools.benchlab.plot_lateral_recess "$out/lateral.png"
```

```{toctree}
:hidden:

lateral_support
```
