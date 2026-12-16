# How much room does a probe have, and in which directions?

**16 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180) ·
[Projection and visibility](boundary_projection.md) ·
[Access along a route](section_openings.md)**

From the center of a cube with one atom at each corner, a probe may
have six distinct windows for escape even when the wall covers
99.99% of the boundary. All six windows can be tiny. Keep the fraction
of sky open, the arrangement of that sky and the clearance of the probe
separate. Only then ask how these observations persist along a route.

## Which area should we compare with the probe disk?

For a passage through a planar screen the physical aperture must contain
the equatorial disk of the crossing sphere. Enough area is necessary.
The position, shape of the aperture and obstacles on the approach also
matter. A sum of projected areas need not even be the area of a clear screen.

In a strict DFND opening the atoms have already been expanded by the
probe radius $r$. The opening measures where its **center** can cross.
Requiring another disk to fit there double counts the probe. Dividing
both wall and opening areas by $\pi r^2$ cancels in their ratio. Instead,
record the limiting radius $r_*$ for a specified passage and its margin
$r_*-r$ or $(r_*-r)/r$ for positive $r$. The dimensionless center area
$H_{\rm face}(r)/(\pi r^2)$ describes room to move at the crossing.

The [eight-sphere control](../../tests/test_corner_cube.py) gives both
failure modes on one geometry. The cube side is 3.50 Å, half-side
$b=1.75$ Å, and the corner atom radius is $a=1.88$ Å. The point farthest
from its nearest corner on a face is the face center. The corresponding
point inside the cube is its center. With strictly positive clearance,

- $0\le r<r_*=\sqrt2 b-a\simeq0.594874$ Å gives one wet component
  and six disjoint openings. Each ray from the center to a free face
  point clears all corners. The distance to the closest corner decreases
  along the ray, attaining its minimum at that face.
- $r_*\le r<\sqrt3 b-a\simeq1.151089$ Å leaves a closed central region.
- At and above the second limit there is no free center. A view from
  the origin is then undefined.

At **0.60 Å** the physical hole in each face measures 1.6260 Å².
The probe disk covers only 1.1310 Å², yet it cannot fit. At **0.40 Å**
the admissible center area per face is just 0.1565 Å², or 31.14% of
the disk, and a straight path exists through each of the six faces.

## How the view changes with probe radius

The strict Python DFND graph and reference topology agree on component
and boundary counts and on witness partitions at nine radii. On the
seven open cases interval checks compare analytic surface areas and
axis projections with the power-cell integrals. The last two columns
use numerical solid-angle quadrature. Input lengths are the binary64
values in nm used by the test. These are geometric checks within the
center hull, with no public feature decision.

| Probe Å | Wall % | Axially projected wall % | One center opening / probe disk | Open sky % | Degree 4 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.10 | 83.154 | 88.657 | 34.4973 | 15.48155 | 0.5700 |
| 0.20 | 87.626 | 91.901 | 5.3361 | 9.89956 | 0.6364 |
| 0.30 | 91.750 | 94.736 | 1.2923 | 5.52907 | 0.6912 |
| 0.40 | 95.464 | 97.174 | 0.31143 | 2.40946 | 0.7317 |
| 0.50 | 98.528 | 99.105 | 0.04647 | 0.56732 | 0.7562 |
| 0.55 | 99.593 | 99.756 | 0.008529 | 0.12628 | 0.7621 |
| 0.59 | 99.994 | 99.996 | 0.0000869 | 0.001482 | 0.7637 |
| 0.60 | 100 | 100 | 0 | 0 | undefined |
| 1.20 | — | — | — | — | undefined |

For $R=a+r$ in the open range let $h=\sqrt{R^2-b^2}$. Subtract
four quarter disks from the square, restoring their four half lenses.
The wall consists of eight spherical octants less the overlaps with
the three adjacent spheres at each corner. The caps do not overlap in
this regime. This gives

$$
H_{\rm face}=4b^2-\pi R^2+4[R^2\arctan(h/b)-bh],
\qquad W=4\pi R(3b-2R).
$$

The first percentage is $100 W/(W+6H_{\rm face})$. Each axial line
through the free middle square minus its corner disks of radius $h$
has two boundary hits up to tangencies of measure zero. Thus the total
projected area is $2(4b^2-\pi h^2)$, including $2H_{\rm face}$ of exits.

For the view at the center integrate $b\,dx\,dy/(b^2+x^2+y^2)^{3/2}$
over one eighth of the face $z=b$, where $0\le x\le b-h$ and
$0\le y\le\min(x,b-\sqrt{R^2-(b-x)^2})$. Split at $x=b-R/\sqrt2$.
Reflect and permute this wedge into 48 equivalents. Divide the total by
$4\pi$. Gauss quadratures of orders 14 and 20 agree to $10^{-10}$ on
fractions and moments. This agreement is a numerical check, without
certified error bounds.

## One wall, a tube or six windows?

Use **signed first-exit directions**. Absolute projections of surface
normals cannot distinguish opposite directions. Condition on direct
escape and weight each observed direction by its solid angle. For two
independent directions $u,v$ from that distribution define

$$
S_\ell=\sqrt{\mathbb E[P_\ell(u\cdot v)]},
\quad \ell=1,2,4,
$$

where $P_\ell$ is a Legendre polynomial. Each value is between zero and
one. A uniform sphere has all three zero. With no observed direct exits
the conditional distribution is undefined. Keep the origin, probe,
sampling resolution and open fraction alongside the three values.

- $S_1=\|\mathbb E[u]\|$ measures one-sidedness. A free hemisphere
  gives $1/2$, even though its even moments match the full sphere.
- $S_2$ measures departure from an isotropic second moment. Two
  opposing narrow cones emphasize an axis. A broad equatorial belt
  can also give a signal. Inspect the map or second moment axes.
- $S_4$ detects structure that survives cancellation of the lower
  moments. Six equally weighted poles along the cube axes give
  $(0,0,\sqrt{7/12})$. Cubic symmetry enforces the first two zeros
  across the entire open range. The last value increases towards
  0.7638 as the openings contract. A large fourth moment alone
  cannot count openings or identify cubic symmetry.

For a circular cap of half-angle $\theta$ set $c=\cos\theta$.
Averaging $P_\ell$ from $c$ to 1 gives $S_1=(1+c)/2$,
$S_2=c(1+c)/2$ and $S_4=|S_2(7c^2-3)/4|$ for $0\le c<1$.
Two equal opposite caps cancel $S_1$ and preserve the even moments
at fixed cap width. To compare at the **same open fraction** $f$,
use $c=1-2f$ for one cone and $c=1-f$ for two. At the 0.10 Å cube
fraction we obtain the following values. The cones are ideal angular
controls, independent of any particular tube or atom arrangement.

| Pattern | Open sky % | $S_1$ | $S_2$ | $S_4$ |
| --- | ---: | ---: | ---: | ---: |
| One cone | 15.482 | 0.845 | 0.583 | 0.049 |
| Two opposite cones | 15.482 | 0 | 0.780 | 0.390 |
| Six cube windows | 15.482 | 0 | 0 | 0.570 |

The [calculation](../../devtools/benchlab/boundary_projection.py)
uses trace-free moments of orders 1, 2 and 4. Their Frobenius norms
times $1,\sqrt{3/2},\sqrt{35/8}$ give these quantities by expansion of
$P_\ell$. Work is linear in the number of supplied directions. This
adds no new ray tests to a saved map. The [analytic and replay tests](../../tests/test_boundary_projection.py)
also use the 8192 equal-area cells at the existing centroid estimates.

| Stored view | Sampled hits | $S_1$ | $S_2$ | $S_4$ |
| --- | ---: | ---: | ---: | ---: |
| Blind well | 3783 | 0.538 | 0.041 | 0.032 |
| Surface groove | 3124 | 0.614 | 0.156 | 0.093 |
| Prism, central gap | 5440 | 0.000 | 0.270 | 0.021 |
| Prism, displaced gap | 5376 | 0.067 | 0.267 | 0.023 |
| Narrow straight tube | 0 | — | — | — |

The tube has two [proved cones](boundary_projection.md) between the
samples. A grid miss cannot establish a wall. An observer moving with the
free centroid can follow a gap and hide its displacement. Compare fixed
stations as well. No finite list of these moments determines the map.

## Next decision under #180

The [oblique window](oblique_window.md) now measures these checks,
including segment reuse, the dry shore normals and the cost of
targeting existing patch points. The proposed decision remains open.

Test one independent passage with oblique, extended openings. Fix the
route, tangent, station, terminal identities and probe radii before
measuring. Screen by opening support first. Where a lateral exit remains
in doubt, compare one transverse plane with a slab of stated half-width.
Resolve the station's connected piece and whether an exit feeds another
confined arm. Measure the lengths of supported access, barriers and
unresolved stretches in Å and in probe diameters.

At fixed station and hull, one possible way to reuse work across radii
is to store $r_{\rm line}(u)=\min_i[d(c_i,[p,q_u])-a_i]$ for each ray,
where $q_u$ is the first hull crossing and $c_i,a_i$ are atom centers
and radii. Compare $r<r_{\rm line}(u)$ under strict clearance. This
describes an entire straight approach. A turn may permit a larger probe.
Recheck the component and the opening at each radius. Test whether adding
angular information improves a decision based on route access and margins
enough to justify its cost.

For a confined stretch look for a sustained lateral barrier. For exposed
transit look for broad lateral access persisting over position and probe
size. Keep axial, single-sided and distributed access distinct. Allow
mixed stretches and uncertainty. Neither a numerical threshold nor a
change in native classification follows from these examples.

```bash
python -m pytest -o addopts='' -q -s tests/test_corner_cube.py tests/test_boundary_projection.py
```
