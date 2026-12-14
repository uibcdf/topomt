# Free volume and its first two moments

**2026-12-14 · [spatial step 2](spatial_characterization_itinerary.md#2-measure-local-moments) · [#179](https://git.uibcdf.org/MolI/topomt/issues/179).**
The [registered protocol](local_moments_protocol.md) fixes the origin,
budgets, controls and comparison. Every integral describes allowed
positions of the probe center in a finite selection at one radius.
These development calculations keep the strict DFN and its original
wet nodes. See the [six-carbon example](../../docs/content/benchlab/synthetic/separated_gates/local_moments.md)
and [paired tubes](../../docs/content/benchlab/synthetic/two_chamber_tube/throat_volumes.md).

## What a single face contributes

A clipped power cell has one controlling atom. Measure $y=x-c$
from its center $c$ and write $R$ for its expanded radius. On the
free part use $p=(y\cdot y-R^2)/2$. Extend $p$ by zero inside the
sphere. Its trace on the sphere vanishes. With outward **unit**
normal $n$ on the planar faces, the divergence theorem gives

$$
m_i=\int y_i\,dV=\int n_i p\,dA,\qquad
G_{ij}=\int n_i p y_j\,dA=Q_{ij}+\delta_{ij}\int p\,dV.
$$

Here $Q_{ij}=\int y_i y_j\,dV$. Since
$2\int p\,dV=\mathrm{tr}(Q)-R^2V$, recover

$$
Q_{ij}=G_{ij}-\delta_{ij}(\mathrm{tr}(G)-R^2 V)/5.
$$

This is a linear combination of fluxes, so each triangle can
contribute separately before summation. $V$ uses the existing
[radial volume primitive](../../devtools/reference_validator/verify/edge_volume.py).
That primitive assigns zero volume flux to a plane through $c$.
Such a plane can have a nonzero integral of $n_i p$. Keep its
triangles for both moment orders. Internal cuts between region
labels follow the free portions of the original power cell. Only
the physical boundaries of each allowed piece contribute.

### Reduce the planar integrals to edges

Write $h=n\cdot y$, constant over the triangle, $t=y-hn$,
$u=t\cdot t$, $k=h^2-R^2$ and $q_+=\max(q,0)$. Then
$p=(u+k)_+/2$. In the plane use

$$
f(u)=\frac{(u+k)_+^2-k_+^2}{8u},\qquad
\nabla_t\cdot(t f)=2(uf)'=p,\qquad
\nabla_t(p^2/2)=p t .
$$

At zero take the continuous extension. Integrate $tf$ against
the outward edge conormal for the scalar integral of $p$. For
the vector integral of $py$, add $hn$ times that scalar to
the edge integral of $(p^2/2)$ times the conormal.

For edge $y(s)=y_0+s e$, $0\le s\le 1$, set $a=e\cdot e$,
$b=y_0\cdot e$, $v=b+as$, $d=u(0)-b^2/a$. Then $u=d+v^2/a$.
Outside the disk, $8f=u+2k$ with an additional $k^2/u$ for $k<0$.
The other integrand $p^2/2=(u+k)^2/8$ is polynomial there.
Use the exact sign of $v^2+a(d+k)$ to select the outside intervals.
For $d>0$ the reciprocal integrates in $s$ to
$\arctan(v/\sqrt{ad})/\sqrt{ad}$. For $d=0$ the oriented radial
factor vanishes. Keep the polynomial tangential term. The code
pairs the unnormalized triangle normal and conormal so that their
normalizations combine into a single rational squared norm.

[Implementation](../../devtools/benchlab/moment_flux.py) uses exact
rational geometry, outward square roots and arctangents and rounds
each signed flux outwards to 256 binary fractional bits. Translate
each owner's integrals to the common origin with the parallel-axis
identities in the itinerary before summing. Keep all ten entries
until normalization. Taking magnitudes or centering each piece
separately can destroy the relative position information.

## Checks and scope

- [Independent subdivision](../../devtools/benchlab/moment_bounds.py)
  works on an integer lattice fine enough for every requested
  bisection. Plane extrema and nearest and farthest ball distances
  admit or reject whole cells. Integrate accepted boxes exactly.
  A boundary cell contributes its volume times the range of each
  monomial widened to include zero. The stack limit counts queued
  children. An exhausted budget preserves uncertain contributions.
  A cell with positive volume can meet the domain only on a face,
  in which case it contributes zero measure.
- [Analytic controls](../../tests/test_local_moments.py) recover the
  offset ball and both hemispheres. About the ball center the
  first moment of a positive hemisphere along its axis is
  $\pi R^4/4$. The diagonal entries are half the full ball values.
  For a unit ball octant in the positive cube the first moment
  is $\pi/16$, each diagonal is $\pi/30$ and each mixed moment
  is $1/15$. These checks test signs, the trace correction, a
  plane through the center, a thin positive piece, full coverage,
  an unequal split, changing origin and an insufficient cell budget.
- [Regional integration](../../devtools/benchlab/regional_moments.py)
  locates free face vertices on the original tetrahedron. The
  original witnesses must name each region exactly once. The area
  of an individual patch is irrelevant for these volume integrals.
  A clipped node may contain several disconnected pieces. Its
  integral is additive over those pieces and supplies no path test.
- [Replay](../../devtools/benchlab/local_moments.py) compares every
  local sum with direct integration of the entire support. These
  share the analytic primitives. The previous volume evidence
  checks the zeroth entry and the original frozen records bind
  graph identities and topology. Subdivision works directly from
  the atoms and convex domain, without power cells or region labels.
  It checks each physical half independently at its own coarser
  budget. [Additional tests](../../tests/test_regional_moments.py)
  isolate each half of B (depth 7) and of the buried tetrahedron
  (depth 8) and require positive independent lower bounds. This
  covers 16 local halves. The signs of the two mixed terms in B
  also have a negative control that swaps their owners.
