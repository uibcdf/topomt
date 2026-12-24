# Recover a relief above a folded base

In the [flat control](index.md), the reference plane is supplied.
Here the six upper rim sites lie on two planes. The construction
places the ridge along $x=0$ so that the upper base is
$z=1-|x|/4$ over $|x|,|y|\leq1$ nm. The four bottom corners
and four buried atoms follow the flat control. The model uses
atomic radii of 2 nm and a probe of $1/8$ nm. One expanded
interior sphere covers every site and hence the whole hull.

## Recover the reference from the raised model

Read candidate atoms from the exposed faces of the captured dry
graph. Fix the observation direction along $+z$ and require the
candidate's projection to be strictly interior to the remaining
projected hull. Remove one candidate site at a time for the
reference construction. An exposed tip must lie above at least one
upper support plane of the reduced hull. The unraised sample
$(0,0,1)$ lies on the original fold and produces no accepted cap.

The reference recovers both upper planes from the remaining sites.
The actual atom balls and probe still come from the complete model.
Clip its dry tetrahedra across the recovered planes and retain the
parts outside the reduced hull. Assign each such part to its
original dry carrier and record the exposed triangles. An independent
exact hull volume difference checks the sum of the clipped pieces.

| Added sample in nm | Vertical height in nm | Clipped cap volume in nm³ | Projected footprint in nm² |
| --- | ---: | ---: | ---: |
| $(0,0,1)$ | 0 | 0 | Empty relief |
| $(0,0,3/2)$ | $1/2$ | $2/3$ | 4 |
| $(1/2,0,11/8)$ | $1/2$ | $1/2$ | 4 |

The projection of each base half has area 2 nm². Its contribution to
the cap volume is its projected area times the tip's vertical
displacement from that half's plane, divided by three. For the
off-ridge sample the displacements are $1/4$ and $1/2$ nm. The
different volumes at the same height reflect the two reference
facets.

Reverse the source ordering for the off-ridge control. The mesh
identity changes. The reference planes, physical measurements and
tip source ID agree. A trusted save and readback in the picometre
unit policy reproduces the reversed capture's exact carrier records.

This is a one-site relief candidate in a supplied direction.
Choosing a direction on a molecular surface, recovering a multi-site
base and registering a `Convexity` have separate acceptance checks.

## Reproduce the study

Use SciPy/Qhull and one strict Python worker from the repository root.

```bash
python -m devtools.benchlab.folded_dry_relief /tmp/folded_relief.json.gz
```

Download the {download}`folded relief receipt <folded_reference_v1.json.gz>`.
