# A chamber window with an off-axis passage

The [wide-window control](../chamber_with_wide_window_and_distal_neck/index.md)
has a proximal window at 2.5 Å and narrower sections at 5 and 7.5 Å.
Here, the four cardinal atoms at the window move **0.15625 Å north**.
Their radii, all longitudinal positions, and the outer hull are
preserved. At the initial probe of 0.9375 Å, the independent
all-atom checker finds four openings in the central box. Both
the checker and strict Python DFN place all four hull mouths in
the center component.

## A straight trajectory can fail before the passage closes

Exact bisection bounds two events at each candidate station. One
event covers the entire transverse plane. The other blocks the
straight segment joining the fixed points in its adjoining spans.
The probe radius intervals near the offset window are

| Event at the 2.5 Å window | Radius interval (Å), rounded outwards |
| --- | ---: |
| First collision on the straight segment | 1.17185–1.17189 |
| Full-plane closure | 1.32809–1.32814 |

The lateral cut at 1.26953125 Å lies between those two events.
Every atom clears a piecewise-straight path from the chamber center
through the displaced opening to the first span. The center and
span share a component in the independent check and in DFND.
The east mouth is already inaccessible from the center. At the
late cut of 1.328125 Å the 2.5 Å plane is covered, and the same
span witness is free in a separate component. The checker and
DFND agree on all fixed witness states relative to the center
and on the component opening counts at both cuts.

## A small section and an early closure locate narrow restrictions

The table compares the registered window with the first covered
plane as the probe grows and the smallest measured section area
at the initial radius. The sixth arm is the laterally shifted
transfer.

| East arm | Reference window (Å) | First plane to close (Å) | Smallest open section (Å) |
| --- | ---: | ---: | ---: |
| Separated necks | 2.5 | 7.5 | 7.5 |
| Nearby tight neck | 2.5 | 4.21875 | 4.21875 |
| Moved neck | 5.0 | 5.0 | 5.0 |
| Two internal constrictions | 7.5 | 7.5 | 7.5 |
| Wide window and distal neck | 2.5 | 7.5 | 7.5 |
| Laterally offset window | 2.5 | 7.5 | 7.5 |

Both rankings identify the same station in each of the six arms
and locate the registered window in two. The compared closure
radii are for fixed transverse sections, so their order does not
enumerate every possible access event along the arm. In the
laterally offset arm the intermediate plane is covered at the
lateral cut, while the true window still has 0.0137–0.0214 Å² of
free section area (bounds rounded outwards).

## A span retains free volume after its witness is excluded

In the nearby-neck case, the 2.5 Å window is covered at the
lateral cut and the fixed point between 2.5 and 4.21875 Å is
excluded. The conservative volume bound in that span's square
sleeve has a zero lower bound. A targeted topology and volume
certificate resolves that span. The clipped sleeve contains one
sealed component with about **0.00028522 Å³** of free volume.
The sleeve between 4.21875 and 7.5 Å has a lower bound of
0.1045 Å³ at the same radius.

This experiment supports using full-section coverage and component
communication together, with positive volume evidence for a span
whose witness is lost. The section and volume measurements retain
physical scope even where the single station rankings cannot identify
the chamber window. [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179)

The [staggered-closure chamber](../chamber_with_staggered_arm_closures/index.md)
tests whether the same radius can delimit multiple arms together.

[Inspect the measurements in Jupyter](inspect.ipynb).
{download}`Exact model <model_v1.json>` ·
{download}`Bounded sections and volumes <measurements_v1.json.gz>` ·
{download}`Independent topology and path checks <offset_reference_v1.json.gz>` ·
{download}`Nearby-span volume certificate receipt <nearby_span_v1.json.gz>`

Reproduce the measurements from the repository root.

```sh
python -m devtools.benchlab.chamber_closure_order measurements.json.gz
python -m devtools.benchlab.chamber_closure_order offset_reference.json.gz --reference
python -m devtools.benchlab.chamber_closure_order nearby_span.json.gz --nearby-span
```

```{toctree}
:hidden:

protocol
inspect
```
