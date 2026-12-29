# How much can the interior grow behind the same entrance?

Keep the [terminal entrance](index.md) and the exposed trench fixed.
Extend the recess by one lattice step at the far end and another
at the bottom. At the probe radius that closes the neck, the enclosed volume
grows from **48.043 to 161.716 Å³**. A probe placed at the old
center sees exactly the same local clearance in both interiors.

## Follow the volume beyond the neck

For each probe we checked the positions its center can occupy inside
the atomic center hull. The original and enlarged models agree on
the trench volume. The two columns for the recess show where the
extra space appears.

| Probe radius (Å) | Trench (Å³) | Original recess (Å³) | Enlarged recess (Å³) | Recess access |
| ---: | ---: | ---: | ---: | --- |
| 0.9375 | 303.177 | 80.295 | 228.780 | Open |
| 1.09375 | 264.202 | 62.478 | 192.726 | Open |
| 1.25 | 229.557 | 48.043 | 161.716 | Enclosed |
| 1.328125 | 213.608 | 41.872 | 147.788 | Enclosed |

At the two smaller radii the trench and recess belong to one
`Pocket` with one `Mouth`. We measured each part by cutting the
internal passage at $x=10$ Å. At 1.25 Å exact contact blocks that
entire plane. The two lower rows therefore use the volumes of
two independently registered features, the open `Pocket` and the
enclosed `Void`. At every radius the original opening stays with
the trench.

```{figure} larger_terminal.png
:alt: At the smallest probe the interior share of center volume grows from 20.9 to 43.0 percent and the wall share from 32.4 to 48.5 percent. The interior stays smaller than the trench at all four probes.

Each bar gives the recess contribution divided by the sum for the
two sides. Above the dashed line the two parts communicate. Below
it they are separate regions. The curved wall follows the expanded
atom spheres. We exclude the artificial cut and the exterior opening
from that area.
```

### Would another cut change the answer?

Move the cut 0.625 Å either way at 0.9375 Å probe radius. Across
all three choices the enlarged recess accounts for 42.95–43.07%
of the center volume and 48.11–48.85% of the curved wall. At
1.09375 Å the ranges are 42.16–42.20% and 47.41–47.85%. The
volume and wall comparisons favor the exposed side at every cut.
Yet blocking just the entrance leaves the entire covered part
without an exit. A part can depend on a single narrow passage
even when it occupies less than half of the space.

The exposed side retains the same 61 wall sites with matching
area intervals at each corresponding cut. The interior grows
from 32 to 54 contributing atoms. Four sites in the enlarged model
(166, 170, 171 and 175) contribute separate patches to both sides,
leaving 111 distinct wall atoms. They still contribute to both
regions after closure. Site comparisons across models use positions
because the source indices change.

## Check both centers

The **fit limit** is the distance to the closest atom center
minus its radius. A probe has to be smaller than this limit.
Both rows use fixed coordinates in the two models.

| Position (Å) | Original fit limit (Å) | Enlarged fit limit (Å) |
| --- | ---: | ---: |
| Old center $(13.75,0,-3.75)$ | 2.703 | 2.703 |
| New center $(15,0,-5)$ | 1.250 | 3.750 |

The old center misses the change entirely. At the new center
the same probe of radius 1.25 Å goes from touching the wall in
the original model to fitting inside a sealed void in the larger
one. In the larger model both centers belong to the same void.

Given the two strict `Topography` results at 1.25 Å, pass the same
point in nm to both. Here the exact limits have equal lower and
upper bounds.

```python
from topomt import pyunitwizard as puw

center = puw.quantity([1.5, 0, -0.5], 'nm')
for topography in (original, enlarged):
    profile = topography.get_probe_access_profile(center)
    sample = profile['samples'][0]
    lower, upper = profile['fit_limit_interval']
    limit = puw.get_value(lower, to_unit='nm')
    print(sample['fit'], sample['access'], round(float(limit), 3))
```

The first line reads `contact excluded 0.125`. The second reads
`free enclosed 0.375`. The limit at a position answers whether the
probe fits there. To know whether it can leave, read `access`.

## What can we infer about the whole feature?

Unlike the [lateral entrance](lateral.md), the enlarged terminal
entrance still allows a straight approach to the neck center from
anywhere on the chosen 10 Å course at both open radii. The two
terminal models also have the same entrance area, closure radius
and exterior opening. They differ substantially in how much space
and wall lie beyond that entrance.

We can report where escape depends on a narrow passage and how much
of the wall lies behind it. This comparison leaves open whether a
groove leads to a principal pocket or the covered end belongs to a
longer groove. `Pocket` remains the [current family](../../../dfnd/classification.md#morphological-refinement)
of the open region. The cut adds no new feature ID.

## Reconstruct the geometry

Use pitch $h=2.5$ Å and atom radius $h/2$. Start with all integer
sites in $[-4,8]\times[-2,2]\times[-4,0]$. Remove the trench
$[-3,3]\times[-1,1]\times[-1,0]$, neck $(4,0,-1)$ and recess
$[5,7]\times[-1,1]\times[-3,-1]$. Multiply by $h$ and number the
255 retained sites in lexicographic order, starting at zero.

The neck plane keeps its four nearest neighbors and its only vacancy.
The [four-arc calculation](index.md#reconstruct-the-geometry) still
applies at $x/h=3.75,4,4.25$. The original opening lies on the top
of the trench. Every other outer face has a full lattice. On the top
face the new row at $x/h=8$ cannot narrow the opening since the
nearer row at $x/h=7$ is complete. A site removed just below
that row is screened by the site above it. Deeper layers cannot
reach the top at the tested radii. The closest
sites at the old center stay $\sqrt{5/2}\,h$ away. At the new center
the nearest distance grows from $h$ to $2h$.

## Evidence and reproduction

The independent validator checked all four full boxes, six
interior boxes and the two positions on both geometries. The
volume bounds have width at most $10^{-9}$ nm³. Each wall atom
was checked geometrically for a patch of positive area. The public
wall measurements for the two sides recover each atom's full area.

Strict Python and Rust used the same SciPy/Qhull inputs, shared
faces, positive-area dry adjacency, one worker and no size filter.
The wet and dry graphs and the reported measurements agreed on each
input. The enlarged captures contributed 413 wet node witnesses and
48 hull witnesses per backend. The independently checked positions
were located again on each result. All seven supplied approaches
to the entrance retained their capacities at both open radii.

| Probe (Å) | Independent geometry | DFND and public measurements |
| ---: | --- | --- |
| 0.9375 | {download}`Reference <larger_terminal_12_reference_v1.json.gz>` | {download}`Replay <larger_terminal_12_v1.json.gz>` |
| 1.09375 | {download}`Reference <larger_terminal_14_reference_v1.json.gz>` | {download}`Replay <larger_terminal_14_v1.json.gz>` |
| 1.25 | {download}`Reference <larger_terminal_16_reference_v1.json.gz>` | {download}`Replay <larger_terminal_16_v1.json.gz>` |
| 1.328125 | {download}`Reference <larger_terminal_17_reference_v1.json.gz>` | {download}`Replay <larger_terminal_17_v1.json.gz>` |

From the development checkout use a fresh output directory `$out`
and the strict release library `$dfn_clip`. The replays read the
frozen references. The figure reads the paired measurements.

```bash
python -m devtools.benchlab.larger_terminal_reference 12/128 "$out/ref-12.json.gz"
for n in 14 16 17; do
    python -m devtools.benchlab.larger_terminal_reference "$n/128" "$out/ref-$n.json.gz" \
        --previous "$out/ref-12.json.gz"
done
for n in 12 14 16 17; do
    python -m devtools.benchlab.terminal_recess "$n/128" "$out/run-$n.json.gz" \
        --case larger_terminal --rust-library "$dfn_clip"
done
python -m devtools.benchlab.plot_larger_terminal "$out/larger_terminal.png"
```
