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
  original witnesses must name each region exactly once. A shared
  face contributes no volume when adding neighboring regions.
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

## Observations and cost

The [six-carbon results](../../docs/content/benchlab/synthetic/separated_gates/moments_separated_gates_v1.json.gz)
recover both opposite signs in B. At 1.0 Å node 0 has left and
right mixed moments of −17.591881 and +17.591881 Å⁵ about the
original origin. At 1.4 Å they belong to nodes 0 and 1 respectively,
now −13.646057 and +13.646057 Å⁵. Their sum is compatible with zero
in both cases. This cancellation cannot locate the change in
connectivity.

The [narrow interval](../../docs/content/benchlab/synthetic/two_chamber_tube/moments_narrow_interval_v1.json.gz)
and [throat-first](../../docs/content/benchlab/synthetic/two_chamber_tube/moments_throat_first_v1.json.gz)
tables retain both meshes. At each of six settings the two meshes
agree on all ten entries over the hull and each physical half.
The modified mesh resolves the narrow upper node 13 even at about
$2.112\times10^{-30}$ nm³, including a strictly negative first
moment along $x$ and three strictly positive diagonal entries.

Across 14 graphs there are 252 wet node observations. Each has
three vectors, one for the whole node and one for each half.
The 42 direct domain integrals give 798 vectors in total. Each
entry is a pair of rational strings. The largest stored interval
widths below use the units of the corresponding columns. The
cell check uses 16 physical halves, including both probes for
the gates and one representative of each equivalent tube pair.

| Route | Volume (nm³) | First (nm⁴) | Second (nm⁵) |
| --- | ---: | ---: | ---: |
| Face reduction, upper bounds on widths | $8\times10^{-70}$ | $3\times10^{-70}$ | $2\times10^{-70}$ |
| Independent boxes, upper bounds on widths | 0.0071 | 0.0026 | 0.0013 |

The first row measures arithmetic enclosure for the supplied
binary64 inputs. It excludes coordinate and radius uncertainty,
incorrect labeling, shared implementation errors and errors in the
physical model. The second row checks agreement at much lower
resolution. All registered widths passed. This diagnostic has no
effect on the strict backend, shape descriptors or public features.

Runs used one CPU on Ixtlilton in `MolI_dev@3.14`. The box column
includes coarser attempts. The flux column includes integration,
allocation and checks of regional sums. Elapsed time also includes
startup, graph queries, frozen-input checks and serialization. Peak
RSS covers the process across all phases. Selection reused frozen
probes. The measurement involved no walks or parameter search.

| Input | Graphs | Boxes (s) | Flux and sums (s) | Elapsed (s) | User CPU (s) | Peak RSS (KiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Six-carbon gates | 2 | 0.547 | 5.793 | 9.03 | 8.69 | 274808 |
| Narrow interval | 6 | 2.016 | 68.063 | 72.83 | 72.24 | 165888 |
| Throat first | 6 | 1.955 | 69.117 | 73.57 | 73.08 | 166088 |

To reproduce in an empty task directory from the source checkout,
set `work` to its path and use the commands below sequentially.
Inspect the bounds before comparing archive hashes across Python
environments. Ackredit records the invocation route.

```sh
python -m devtools.benchlab.local_moments separated_gates "$work/moments_separated_gates_v1.json.gz"
python -m devtools.benchlab.local_moments narrow_interval "$work/moments_narrow_interval_v1.json.gz"
python -m devtools.benchlab.local_moments throat_first "$work/moments_throat_first_v1.json.gz"
python -m pytest --receptor=llm -q tests/test_local_moments.py tests/test_regional_moments.py
```
