# A chamber with a short east arm

The east window of this four-mouth chamber is 2.5 Å from the center.
Its east mouth follows at 3.75 Å. The 1.25 Å arm is shorter than the
2.5 Å terminal sleeve used in the previous
[arm-width comparison](../chamber_with_adjacent_necks/sustained_width.md).
Forcing a sleeve of that size would include part of the chamber.

The model starts from the long-arm chamber. Two exterior east layers
are removed and the last retained layer moves inward to 3.75 Å. The
remaining 80 atoms keep their radii and source identities. The west,
north and south arms keep their original geometry.

The [registered measurement](protocol.md) starts the terminal sleeve
beyond the far edge of the last inferred constriction interval. It
also bounds the free area over each complete position interval instead
of evaluating only its midpoint. The
[comparison](comparison.md) reports the short arm and the
[tapered arm](../chamber_with_tapered_arm/index.md) alongside four
previous controls.

At a 0.9375 Å probe, the all-atom reference finds a four-window chamber
inside one four-mouth channel. The strict Python DFN confirms one wet
component with 43 local regions. `Topography` shows a `Channel` and
four `Mouth` children. The terminal sleeve now spans 1.230469 Å and
selects a position interval containing the verified east window at
2.5 Å on all three station grids.

[Inspect the area bounds and arm measurements in Jupyter](inspect.ipynb).
{download}`Exact short-arm model <model_v1.json>` ·
{download}`Refined constriction locations <locations_v1.json.gz>` ·
{download}`Area and volume checks <measurements_v1.json.gz>` ·
{download}`Independent geometry and scores <evaluation_v1.json.gz>`

```{toctree}
:hidden:

protocol
comparison
inspect
```
