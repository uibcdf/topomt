# Who owns the wall when two pockets share a carrier?

At a probe radius of 1.4 Å, focus on nested boxes spanning the
covered central plane of [separated gates](index.md). The boxes have
the same transverse bounds, $|y|\leq 0.3125$ Å and $|z|\leq 1.25$ Å.
The central barrier covers the complete section at $x=0$.

An exact all-atom power-cell certificate enumerates the connected
free pieces of each box. Match their free vertices against the DFND
mesh. Clip each carrier independently to the box and count it for a
piece only when it intersects a positive-volume part of its free
space. Compare the contact dimension of each atom with a separate
power-cell calculation. Atomic IDs below are zero-based source rows.

| Longitudinal bounds | Free pieces | Left wall atoms | Right wall atoms |
| --- | ---: | --- | --- |
| $\lvert x\rvert\leq 5.3125$ Å | 2 | 0, 1, 2, 3 | 0, 1, 4, 5 |
| $\lvert x\rvert\leq 2.5$ Å | 2 | 0, 1 | 0, 1 |
| $\lvert x\rvert\leq 0.625$ Å | 0 | Empty support | Empty support |

In the widest box, each piece intersects three carriers and two
carriers contribute to both pieces. The same tetrahedron can
therefore provide support to distinct wet features without sharing all
their wall atoms. The inner cut removes the terminal wall contributions
while retaining both pockets. In the smallest box, no center fits.

## Check contacts with zero wall area

Two additional small atom-ball controls retain the relevant limiting
geometry inside specified boxes. Each changes the placement or size of
one obstacle and recomputes the entire local free partition.

| Control | Geometry read inside the box |
| --- | --- |
| Opposite dry tip | As the tip is moved away from the wet center by sampling three offsets, its contact changes from a patch to the point $(0,0,15/64)$ nm, then disappears. |
| Three-site belt | Increasing the middle radius changes its contact from absent to a curve, then to a patch. At equality its limiting centers in the box lie on $x=0$, $y^2+z^2=1/16$ nm². |

An isolated point and a curve both make an atom contactable. Their
wall area is zero. The receipt records the exact point or a chord
with a unique crossing, and the free approach witness.

## Recover the same finding after save

The trusted snapshot retains the original parent, its mouth and the
measurement box. Rename both feature IDs and repeat the measurement
with picometres as the default length unit. The contact and carrier
records match. A second parent in the same capture and an independent
capture with the same result key both reject the original evidence.
Reversing atom order preserves the two source-indexed wall lists.

## Resolve wall contributions by supplied labels

Assign the synthetic participant label A to source atoms 0–3 and B
to atoms 4–5. The left piece of the widest box has wall contributions
from A. The right has contributions from A and B. Both pieces of the
inner box have contributions from A. The strict result has zero dry
banks on the same queried structure. Participant labels are input
data in this control. Adding atom 1 to both selections retains its
membership in both. The physical wall atom union remains unchanged.
These local wall contributions give the
atom-resolved evidence for a later molecular interface study.

## Reproduce the study

Run in the TopoMT development environment with SciPy/Qhull and one
strict Python worker.

```bash
python -m devtools.benchlab.bounded_feature_ownership /tmp/local_atom_ownership.json.gz
```

Download the {download}`exact observation receipt <local_atom_ownership_v1.json.gz>`.
