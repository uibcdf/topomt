# Must a probe use this particular passage?

**Prediction before measuring route supports, 16 December 2026.**
Use the [unchanged lattice](protocol.md) at $r=1.875$ Å. The
[earlier calculation](index.md#where-can-the-probe-change-lanes)
establishes the central barrier. Here we test which parts are
necessary between **fixed points**, and assign volume and wall area
to individual passages without duplicating their common approaches.

## Geometry and predictions

Work in nm with grid spacing $d=1/2$, half spacing $b=d/2$ and
expanded radius $R=5/16$. Fix the entry at $(-d,b,b)$ and the exit
at $(d,b,b)$. In the slab $|x|\le h=3/16$ each of the four squares
in the $yz$ plane has covered edges since $x^2+b^2\le R^2$. The four
center lines $(x,\pm b,\pm b)$ are free since $2b^2>R^2$. Each free
point can move to its own square center at fixed $x$ by increasing its
distance to the nearest grid site.

- Check the partition within $|x|\le w$ at $w=5/32,6/32,7/32$.
  Predict four, four and one connected regions respectively. Above
  $h$, a gap at the edge midpoint joins adjacent squares near each
  end. Equality leaves just a tangency and admits no passage. Use
  the original 27 obstacles even when their centers lie outside the slab.
- Approach $x=-b$ along the entry line. In that plane switch the sign
  of $y$, then $z$, as needed to reach the chosen lane. Travel straight
  to $x=b$, undo the switches in reverse order and leave by the fixed
  exit. Each leg keeps two coordinates halfway between sites. Expect
  four feasible routes of lengths 10, 20, 20 and 30 Å, all with minimum
  clearance above the required radius of $\sqrt{2}b-R$ nm.
- No individual lane is necessary. Their union is necessary because
  every crossing passes through $x=0$. For each of the 16 subsets of
  lanes, test removal of their central parts. A remaining lane supplies
  a bypass witness. The all-lane cut has a geometric separation proof.
  No inference rests on exhausting a finite list of candidate paths.

## Disjoint measurements

Use the whole left and right approaches beyond $x=\pm h$ once each.
Inside the slab split by $y=0$ and $z=0$. Compare one bin per lane
with two bins per lane, first split at $x=0$ and then at $x=1/16$.
Each box has disjoint interior. A shared cut carries zero volume
and zero curved wall area. Count only the original free hull as exterior.
A cut through a lane creates no mouth. Do not assign the shared approaches
to four separate tubes.

An independent integral follows by reflecting the distances to the
nearest $y$ and $z$ grid planes. In one lane the blocked volume equals
the spherical zone $|x|\le h$ minus four disjoint caps beyond
$|y|,|z|=b$ in the reflected coordinates. These caps fit in the zone
since $h^2=R^2-b^2$. Write $t=R-b$ and $C=\pi t^2(R-t/3)$.

$$
V_{\rm lane}=2hd^2-2\pi(R^2h-h^3/3)+4C,\qquad
A_{\rm lane}=4\pi Rh-8\pi Rt.
$$

Each of the four incident atoms contributes one quarter of this curved
area. The central atom belongs to all four lanes. No free part of the
original hull lies in these bins. For the whole block, reflect one
elementary cube to a centered box full of one sphere clipped by six
disjoint caps. Thus

$$
V=8(d^3-4\pi R^3/3+6C),\qquad A=8(4\pi R^2-12\pi Rt).
$$

Require overlapping interval bounds for these predictions, each atom's
sum against the uncut boundary, and every lane under both subdivisions.
Require widths no larger than $10^{-12}$ in nm³ or nm². Keep the
connected region, original physical opening IDs and registered parent
throughout. These measurements concern center space. They do not
assign the swept probe body or independently register new features.
