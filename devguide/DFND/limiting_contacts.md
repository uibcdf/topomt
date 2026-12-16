# Which atoms can the probe touch?

**15 December 2026 · [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180).**
In [separated gates](../../docs/content/benchlab/synthetic/separated_gates/index.md),
two pockets at 1.4 Å have the same six atoms in `atom_indices`. The probe
can approach four of the six from each pocket. The two lists share only
atoms 1 and 2 in PDB numbering. Conversely, a probe in the five-atom
control can touch an atom outside its wet tetrahedron.

These examples separate membership of a carrier, limiting contact and
positive area on an atom. The [checker](../../devtools/benchlab/limiting_contacts.py)
is a developer experiment. Keep the current public fields and feature
registration unchanged pending review of the [atom roles](../topography_conceptual_contract.md).

## Results on two BenchLab inputs

Use the packaged PDBs and native radii. The [replay tests](../../tests/test_limiting_contacts.py)
pin the file hashes and use the received binary coordinates, atom identities,
radii and probe in nm. Both queries select `shared_faces` and `positive_area`
with the Python backend and one worker. Atom lists below use PDB serials.
Areas are per finite component, rounded to six decimals in Å².

| System | Probe (Å) | Openings on this component | Atoms with a patch | Wall for the center (Å²) | Contact on the atoms (Å²) |
| --- | ---: | ---: | --- | ---: | ---: |
| Regular tetrahedron | 1.2 | 4 | 1, 2, 3, 4 | 7.846019 | 2.696195 |
| Regular tetrahedron | 1.4 | 0 | 1, 2, 3, 4 | 1.135475 | 0.341469 |
| Regular tetrahedron | 1.7 | No finite component | — | — | — |
| Separated gates | 1.0 | 1 | 1, 2, 3, 4, 5, 6 | 29.204489 | 11.577637 |
| Separated gates, $x<0$ | 1.4 | 1 | 1, 2, 3, 4 | 13.491480 | 4.057271 |
| Separated gates, $x>0$ | 1.4 | 1 | 1, 2, 5, 6 | 13.491480 | 4.057271 |

At 1.4 Å the tetrahedron still has a wall around its void. Placing a
probe in the void and arriving from outside are different experiments.
For separated gates, the [covered plane](../../docs/content/benchlab/synthetic/separated_gates/index.md)
at $x=0$ keeps the two parents apart. On either side a center is at
least 8 Å from the opposite pair of terminal atoms, far beyond their
3.1 Å expanded radius. The tests assign each result by the signs of
its region witnesses, independently of the order of the pockets.

## Definition and units

Fix a connected region $C$ of strictly admissible centers in the closed
atom-center hull $H$. Write $\rho_i=R_i+p$ and
$\pi_i(x)=\|x-a_i\|^2-\rho_i^2$. Define

$$
L_i(C)=\{x\in\overline C:\pi_i(x)=0\},\qquad
q_i(x)=a_i+\frac{R_i}{\rho_i}(x-a_i).
$$

$L_i$ consists of **limiting centers**. A strictly admissible center
always has a gap to every atom. The physical contact is $q_i(x)$ on the
original sphere. It lies in $H$ by convexity and is at distance $p$ from
$x$. For every other atom $j$, the triangle inequality gives
$\|q_i(x)-a_j\|\ge\|x-a_j\|-p\ge R_j$. Thus no other atomic interior
covers the point, including at a simultaneous contact.

The [wall flux](opening_shape.md#measuring-the-curved-boundary) measures
the two-dimensional area $W_i$ on the expanded sphere. Radial scaling gives
the area on the physical atom,

$$
A_i=(R_i/\rho_i)^2 W_i.
$$

Apply the factor per atom before summing. Holding $\rho_i=25/4$ fixed
while changing $R_i$ from 2 to $5/2$ in the control below preserves the
center wall and multiplies the physical area by $25/16$. The checker
keeps both intervals in nm². This contact area is specific to the
component, hull and spherical probe. It does not establish a ligand
interaction, chemical preference or binding affinity.

## How to decide contact from the correct side

Use the [checked local power cells](shore_reach_bounds.md#how-to-prove-exclusion)
with all selected obstacles. Let $V_j$ be the convex cell where $\pi_j$
is minimal. On this cell the center is free precisely when $\pi_j>0$.
For each free vertex $v$ labeled with the requested region, intersect
$V_j$ with a closed halfspace. For target atom $i$, retain the face
where powers tie,

$$
P_{ijv}=V_j\cap\{(x-a_j)\cdot(v-a_j)\ge \rho_j^2\}
             \cap\{\pi_i(x)=\pi_j(x)\}.
$$

The last equality holds throughout the clipped cell for $i=j$. Otherwise
the difference is affine and nonnegative there. The vertices with equal
powers generate the entire tied face, even when it has lower dimension.

**Sufficiency.** On the sphere $\pi_j(x)=0$, the halfspace is equivalent
to $(x-a_j)\cdot(v-x)\ge0$. For $0<t\le1$ the segment toward $v$ stays
inside $V_j$ and has power

$$
2t(x-a_j)\cdot(v-x)+t^2\|v-x\|^2>0 .
$$

It approaches $x$ from the required region. A tied target $i$ can be
touched even when its own power cell contains no free vertex.

**Necessity.** Take a sequence of free centers in the region approaching
a contact. Pass to a subsequence inside one closed cell $V_j$. For each
center $y$, a vertex maximizing $(y-a_j)\cdot v$ connects to $y$ by the
same increasing-power argument. It has the correct label. Choose another
subsequence with one fixed vertex among finitely many. Taking the limit
in $(y-a_j)\cdot(v-y)\ge0$ gives the halfspace above. All powers at the
limit are nonnegative and $\pi_i=0$, so $\pi_j=0$ as well.

This proves that the union of these sphere sections recovers the
contact set. It covers tangencies accessible from a neighboring tied
site as well as ordinary wall patches.

### Dimension without an area cutoff

Bound $\pi_j$ on each nonempty $P_{ijv}$ with rational predicates.
Its maximum occurs at a vertex. A negative vertex already proves a
negative minimum. Otherwise project the site onto the polytope, checking
face interiors, edges and vertices. This matters when a sphere cuts a
circle in the middle of a face even though every corner is outside.

| Section | Conclusion |
| --- | --- |
| All powers strictly positive or all strictly negative | `excluded` |
| Minimum or maximum exactly zero | `isolated`. Strict convexity gives a unique minimizer or finitely many maximizing vertices. |
| Both signs, dimension 1 | `isolated`. A segment intersects the sphere in at most two points. |
| Both signs, dimension 2 | `curve`. A circular arc of positive length exists. |
| Both signs, dimension 3 | `patch`. A spherical patch of positive area exists. |

With both signs, move the negative point slightly toward the vertex
centroid while keeping its power negative by convexity. A chord from a
positive vertex to this relative-interior point crosses the sphere
exactly once in the relative interior. The sphere intersects the affine
span transversely there because that span contains a negative point.
This proves the stated dimension.

Keep the largest dimension and one witness per region and atom. This
does not count disconnected patches or enumerate every tied contact.
`limit_nm` and `contact_nm` give an exact point when an extremum is zero.
Otherwise `chord_nm` identifies the unique crossing, possibly irrational.
Apply the same interpolation parameter to `contact_chord_nm`. The endpoints
are construction data. `approach_nm` is a free vertex. The point checker
`_at_limit` also reports all simultaneous contacts at a proposed rational
limit. Multiple approach cells may prove the same contact. Areas come
from the flux integral once per atom and parent.

## Controls with exact thresholds

### The opposite dry tip

Use $u=1/16$ nm and express all lengths here in units of $u$. Take the
[five-atom geometry](dry_contacts_and_probe_reach.md#five-atoms-give-a-threshold-we-can-solve)
with lower tip $(0,0,-h)$. The original example with $R=5/2$, $p=7/2$
and $h=21/8$ has a limiting center at $z=27/8$ and physical contact at
$z=-1/8$. The lower atom contributes approximately
$3.2026055\times10^{-5}$ nm² of center wall and
$5.5600790\times10^{-6}$ nm² of physical contact.

Now fix $R=2$, $p=17/4$, so $\rho=25/4$. All three variants retain one
finite component, one opening and a dry lower tetrahedron. The free
center $(0,0,4)$ covers $(0,0,-1/8)$ in the dry cell in all three.
The base bound requires $z\ge15/4$ for a limiting center. The uppermost
point of the lower expanded sphere has $z=\rho-h$.

| $h$ | Highest $z$ | Contact with the lower tip |
| ---: | ---: | --- |
| $19/8$ | $31/8$ | Patch. The axis point has slack to all four other atoms. |
| $5/2$ | $15/4$ | One point. The three base atoms and the lower tip tie. Moving upward gives a free approach. |
| $21/8$ | $29/8$ | Excluded. Every possible center is too far away. |

At $h=5/2-2^{-24}$, the wall is about $4.16\times10^{-17}$ nm².
At $h=5/2+2^{-24}$ contact is excluded. This is a numerical control
on exactly represented inputs, far below meaningful coordinate precision
for a structural measurement.

### A curve between absence and positive area

In the same units set $p=7/2$. Put three sites at $(-3,0,0)$,
$(0,0,0)$ and $(3,0,0)$ with expanded radii $5,\rho,5$. Complete the
hull with $(0,16,0)$ and $(0,0,16)$ of expanded radius 4. On the
middle expanded sphere both outer atoms permit contact only when
$6|x|\le\rho^2-16$. The hull retains the first quadrant in $y,z$,
and the distant atoms leave this portion clear at the tested radii.

At $31/8$ the middle atom is unreachable. At 4 the contact is an
entire quarter circle, with three simultaneous contacts at every point.
At $33/8$ write $b=(\rho^2-16)/6$. The wall is a quarter of a belt of
height $2b$. Its exact area $\pi\rho b\,u^2$ agrees with the flux interval
at about 0.008568721 nm². The atomic contact area is about 0.000196711 nm².
The middle atom is a carrier vertex throughout.

## Reproduction and scope

The checker verifies [mesh coverage and dry cells](sweep_refinement.md#sum-over-dry-cells)
and [local connectivity](component_shore_reach.md). It rebuilds the
unsplit hull with the reference validator, matches one anchor per parent
bijectively, and repeats the dimension test without tetrahedra. Both
partitions share the section algorithm. The analytic controls and the
separate flux calculation test its interpretation. A provably incompatible
area or a different dimension stops the replay. An interval straddling
zero cannot independently confirm a positive patch.

Run `python -m pytest -q tests/test_limiting_contacts.py` in the checkout.
For the table, print representative values from the retained intervals.

```python
from tests.test_limiting_contacts import _benchlab

for name, radii in (('regular_tetrahedron', (1.2,1.4,1.7)), ('separated_gates',(1.0,1.4))):
    for p in radii:
        topo, rows = _benchlab(name, p)
        graph = topo.dfnd.raw['region_graph']
        print(name, p, len(graph['openings']), len(graph['components']))
        for parent in graph['components']:
            per_atom = {i+1:r for (c,i),r in rows.items() if c == parent['id']}
            sites = [i for i,r in per_atom.items() if r['kind'] == 'patch']
            areas = [100*sum(r[k].lower for r in per_atom.values())
                     for k in ('wall_area_nm2','contact_area_nm2')]
            print(sites, *(float(x) for x in areas))
```

The method currently targets small checked hulls, distinct atom centers,
positive radii and a positive probe. It examines many vertex and atom
pairs and verifies both decompositions. Larger inputs need separate cost
measurements. No public change to `atom_indices`, `accessible_atom_indices`,
lining, feature promotion or the default query follows from this study.

The [passage study](wall_sections.md) follows positive-area patches
along the groove and tube. With one verified parent the wall test
simplifies to checking both signs in a cut power cell. A missing patch
there leaves point and curve contacts open.

On Ixtlilton in `MolI_dev@3.14`, one CPU reproduced the table in 8.36 s
with 285516 KiB peak RSS. The 103 selected tests passed in 75.77 s. They
cover contact dimensions, flux, reach, sweep, selected public and
attribution paths, and reporting. Ruff, focused mypy and offline
guide checks passed. Full-suite, installed-build, backend matrix and
remote CI validation remain outside this incremental checkpoint.
