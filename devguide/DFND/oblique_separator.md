# Recover a vertical separator orientation from wall support

This [BenchLab transfer](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/oblique_separator.md)
supports [#179](https://git.uibcdf.org/MolI/topomt/issues/179) and
[#180](https://git.uibcdf.org/MolI/topomt/issues/180). The selector
receives the model, two basin witnesses in the horizontal plane
and the height window. The original witnesses lie at `y = 0`.
It uses the native wall records
and first checks that the witnesses belong to the same finite DFN
component. Only the four centers of the displaced column are sheared
in the test input. This gives the column new in-plane orientation
while keeping the coordinates exactly representable in binary64.

## Plane search and verification

Enumerate the anchor bisector and vertical planes through pairs of
positive-area wall atoms in the height window. Keep planes separating
the two anchors and canonicalize the integer normal and its offset.
For a plane with horizontal normal $n$, equation $n\cdot(x,y)=c$,
and tangent $d=(-n_y,n_x)$, use the rational chart
$(x,y)=cn/D+td$, where $D=n\cdot n$. The induced squared distance in
the plane is $D(\Delta t)^2+(\Delta z)^2$. A sphere of radius
$R_i=r_i+r_\mathrm{probe}$ with center $a_i$ has squared section radius
$R_i^2-(n\cdot(a_{ix},a_{iy})-c)^2/D$.

Clip the transverse interval against the hull footprint. Extend the
circle sweep to the weighted metric and enclose roots for circle extrema,
pair intersections and footprint-edge contacts. The number of positive
gaps is constant on each certified open event band. At each band sample
check all gap witnesses and both basin witnesses with native horizontal
slice point location. Accept a reclosure only when the verified band
sequence contains a closed interval between two open bands. Rank by
the longest closure with interval comparisons and retain overlapping
scores as alternatives. Record a candidate whose witnesses disagree
with the native pieces as unresolved.

## Observations

All six pairs from the four wall atoms (source IDs 5, 6, 7 and 17)
propose the same plane, $4x+y=3/8$ with coordinates in nm. Of 30
proposals, 27 have no reclosure under the sweep, one is verified and
two remain unresolved. The latter have normals `(12, 5)` and
`(236, 107)`. Their line-gap witnesses do not have the required
membership in the native sectional pieces. The event bands on the
verified plane have 0, 0, 1, 2, 1, 0, 0, 1 and 2 gaps. The
reclosure interval spans about 0.094127 Å.

The independent reference obtains the three transition heights from
the sphere-pair quadratics in the sheared column's metric. It builds
and checks exact three-dimensional power-cell certificates for five
thin slabs and a capped volume. The slabs are separate, connected,
separate, connected and connected. The cap through the third slab's
central height of 3.046875 Å is connected, with two exterior openings.
The displaced axial control recovers its offset and normal `(1, 0)`.
The detached control has a finite interior DFN route and no reclosure
among its 45 proposals.

The result qualifies the search on one oblique column and the two
controls. The [paired overhangs](#two-equally-ranked-physical-walls)
exercise multiple verified planes. The
[inclined overhangs](#supplied-planes-that-lean-with-height) check
supplied nonvertical planes. The
[restricted plane search](#infer-the-lean-and-offset-in-a-prescribed-direction)
recovers lean and offset along a supplied horizontal direction.
The [spatial search](#infer-yaw-and-lean-together) recovers both
angles for planes with fixed transverse sides. Footprint
switches and nonplanar walls remain open. Public feature
promotion requires a separate study.

## Reproduction

```bash
python -m devtools.benchlab.oblique_separator reference "$scratch/reference.json.gz"
python -m devtools.benchlab.oblique_separator observe "$scratch/python.json.gz" --backend python
python -m devtools.benchlab.oblique_separator observe "$scratch/rust.json.gz" --backend rust
cmp "$scratch/python.json.gz" "$scratch/rust.json.gz"
```

The run used TopoMT source at `8c11886d` plus this study, SciPy 1.18.1
with Qhull, NumPy 2.5.5 and Python 3.14.10 from `MolI_dev@3.14`.
The recorded Ackredit producer version comes from the editable
installation's metadata. On one idle-priority CPU on Ixtlilton, the
reference took 4.20 s and about 150 MiB peak RSS. The observations
include all three controls and took 6.09 s in Python and 5.84 s with
Rust clipping, each below 160 MiB peak RSS.

The focused checkpoint passed 52 tests, Ruff, mypy and the Sphinx
build. Both earlier sweeps replayed byte for byte. Full-suite and
Python matrix evidence belongs to the regular validation checkpoint.

| Artifact | SHA-256 |
| --- | --- |
| Oblique input | `cdb421e3b029688a50d688c8b0e7b283be3b2948eacc93c2be48e3545284e0f8` |
| Independent reference | `41b7424f6b0cdd41ec5d2b69633538f4799861e46d66c552d4531ad7a04bf5c9` |
| Python and Rust observations | `7c0cff7f1f73b46a2ad442cb41ad28318027c87e71a3299a8f95ea9dc8434791` |
| Rust clipping binary | `98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2` |

## Transfer to off-center basin witnesses

Use both horizontal coordinates to build the anchor bisector and
test the signs of the two witnesses relative to a proposed plane.
Canonicalize the first nonzero component of the integer normal.
This lets a normal parallel to the y-axis participate and makes
the plane search independent of the input order.

Keep the atomic model fixed and run the [reserved witness pairs](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/oblique_anchor_protocol.md).
The two opposite-basin pairs recover `4x + y = 3/8` in nm, with
the same three transition intervals as before. Of 35 rising-pair
and 33 falling-pair proposals, each has one verified separator
and two unresolved alternatives. The three same-basin candidates
have no reclosure. The exact reference certifies the clearance
of each witness column across the height window and checks all
15 slab and three capped-volume queries. The native slice
memberships reproduce the five connection states for each pair.
Reversing the rising pair changes the endpoint order in the
diagnostics and preserves its proposed planes and their evidence.

```bash
python -m devtools.benchlab.oblique_anchor_transfer reference "$scratch/reference.json.gz"
python -m devtools.benchlab.oblique_anchor_transfer observe "$scratch/python.json.gz" --backend python
python -m devtools.benchlab.oblique_anchor_transfer observe "$scratch/rust.json.gz" --backend rust
cmp "$scratch/python.json.gz" "$scratch/rust.json.gz"
```

In `MolI_dev@3.14` on one idle-priority CPU, the independent
reference took 4.11 s and about 150 MiB peak RSS. Full observations
took 7.33 s with Python clipping and 7.31 s with Rust clipping,
each below 160 MiB peak RSS. The original oblique study replayed
byte for byte.

The scoped checkpoint passed 55 tests, Ruff, mypy and the
Sphinx build. The regular validation checkpoint owns the full
suite and Python matrix.

| Artifact | SHA-256 |
| --- | --- |
| Witness input | `4f79caed59f2e6cde1b0a081738663ad6459c98c8575d8a33a50b4ebfb9cbe8c` |
| Independent witness reference | `6a12fd85e42d7485e166459290991054c258e3ee5a6d4c980b2dbf53a8675af4` |
| Python and Rust witness observations | `691419234a83874de2ff5e7719ccddbf9254b6108315f672ee43f2f9e44aeb1c` |
| Rust clipping binary for the transfer | `277930f7bfd12d4255ca863c30c0a73b752702615ed99e9d45ec64631c075c83` |

## Two equally ranked physical walls

The [paired overhangs](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/paired_overhang.md)
place two copies of the displaced column in series at `x = -1/4 nm`
and `x = 1/4 nm`. Only the four sites of each column intersect its
plane after expansion by the probe. The separate circle-pair
quadratics yield the same transition bounds for each wall. The
detector receives the outer witnesses alone. The center witness
is reserved for spatial validation.

The native search returns `ambiguous` with both reference planes.
Each receives six pair proposals from its own four wall sites.
There are 31 other candidates without a closure between open bands.
Both verified planes have the same closure interval of about
0.110076 Å. The three witnesses occupy 3, 1, 3, 1 and 1 distinct
regions in the registered sections. The validator agrees on all
15 slab pair queries and connects all three pairs in the volume
capped at 3.046875 Å. The native finite graph connects the outer
witnesses in five crossings.

This tie concerns the choice of a single separator. The two walls
are physically present. The paired geometry gives simultaneous
closure on two parallel planes. The [staggered variant](#staggered-openings-and-a-path-that-changes-height)
isolates local aperture evidence from end-to-end sectional passage.

```bash
python -m devtools.benchlab.paired_overhang reference "$scratch/reference.json.gz"
python -m devtools.benchlab.paired_overhang observe "$scratch/python.json.gz" --backend python
python -m devtools.benchlab.paired_overhang observe "$scratch/rust.json.gz" --backend rust
cmp "$scratch/python.json.gz" "$scratch/rust.json.gz"
```

In `MolI_dev@3.14` on one idle-priority CPU, the independent
reference took 4.41 s. The observations took 3.21 s with Python
clipping and 3.08 s with Rust clipping. All stages used less
than 160 MiB peak RSS.

The scoped checkpoint passed 58 tests, Ruff, mypy and the Sphinx
build. The regular validation checkpoint owns the full suite and
Python matrix.

| Artifact | SHA-256 |
| --- | --- |
| Paired-column input | `8c575e8a9196db6d7f0709a40aa92e1c212afe4be97077a09c34c7122ccfe970` |
| Independent reference | `16dbc3fae251399804488caaa8dde959a70178d947a0b4fecf16a25c0b6fb054` |
| Python and Rust observations | `631ef4927fbc3690a27d2bd523fe9d70c66a4ed9579fd2c6ad2945f2062a13b9` |
| Rust clipping binary | `277930f7bfd12d4255ca863c30c0a73b752702615ed99e9d45ec64631c075c83` |

## Staggered openings and a path that changes height

The [staggered variant](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/staggered_overhang.md)
raises the eastern column by `1/256 nm`. The independent
sphere-pair quadratics give the following transition heights.

| Column | Northern opening (Å) | Northern closure (Å) | Southern opening (Å) |
| --- | ---: | ---: | ---: |
| West | 2.948523 | 2.964430 | 3.074506 |
| East | 2.987586 | 3.003492 | 3.113568 |

For each wall and height band, take the lower bound on each
ball's horizontal section at the farther vertical endpoint.
Merge the resulting guaranteed blocked intervals. On the east
wall they cover the full transverse interval from 0 to 2.96875 Å.
On the west wall they cover the interval from 2.96875 Å to
3.046875 Å in three contiguous bands. A path between the two
outer witnesses has to cross both planes. These covers rule
out such a path at every fixed height within the cap. The
power-cell validator connects all three witness pairs in that
volume. The explicit route uses seven clear segments and crosses
the west and east walls at 2.958984 Å and 2.998047 Å, respectively.
The native DFN trace binds that route to one finite component.
All 21 slab pair queries agree with the native sections.

In the original run the west search reported an unresolved candidate
because the upper limit, `5/16 nm`, is an exact critical height of
its sphere sections. The east search resolved its own plane.
Both adjacent searches recovered their reference planes and
transition heights in a diagnostic window with upper limit
`161/512 nm`.

### Exact events at window limits

A point enclosure at a window limit is recorded in
`boundary_events` with its height and contributors. The sweep
uses only strictly interior events to bound its positive-width
bands. If an event enclosure of positive width intersects a
limit, the proposal remains unresolved. A gap already present
in the first sampled band gives no first-opening height in the
open window.

With this rule each adjacent search recovers its wall in the
registered window. The west plane reports contacts from source
atoms 5 and 7 at the upper limit. The outer-witness search has 31
candidates without a reclosure and two unresolved candidates in
both windows. For each true plane, the same-slice test requires a
gap and the outer witnesses to share a sectional piece. A local
aperture here is compatible with an outer witness in another
piece. The scope of that criterion remains under
[#179](https://git.uibcdf.org/MolI/topomt/issues/179) and
[#180](https://git.uibcdf.org/MolI/topomt/issues/180).

```bash
python -m devtools.benchlab.staggered_overhang reference "$scratch/reference.json.gz"
python -m devtools.benchlab.staggered_overhang observe "$scratch/python.json.gz" --backend python
python -m devtools.benchlab.staggered_overhang observe "$scratch/rust.json.gz" --backend rust
cmp "$scratch/python.json.gz" "$scratch/rust.json.gz"
```

The independent reference took 5.82 s. The original observations
for both windows and the route took 12.23 s with Python clipping
and 11.88 s with Rust clipping. The current observations took
11.21 s with Python and 10.21 s with Rust. These are whole-stage
measurements on one idle-priority CPU in `MolI_dev@3.14`. Peak
RSS was below 165 MiB. The paired and original overhang controls
replayed byte for byte on the revised sweep.

The original scoped checkpoint passed 47 tests. The endpoint
checkpoint passed 52 tests, Ruff, mypy and the Sphinx build.
Full-suite and Python matrix checks belong to the regular
validation checkpoint.

| Artifact | SHA-256 |
| --- | --- |
| Staggered-column input | `db5a22690369af0e0dcb5e611c30d8214f51d7c79f08a786dc1ef53b21a89a7b` |
| Independent reference | `6bfd1958d9d8ebd751591e64b72bd8729567f3cf787cbb246bf9a89a333e5acf` |
| Original Python and Rust observations | `3821a48797eccedf5676d03f51d67c748cb638ede18f31f2cfa1f16a002da4f1` |
| Current Python and Rust observations | `a5fe6dcfd9d126c3880f2e7ac682ae2f9382408b0046029136d653891e22b760` |
| Rust clipping binary | `277930f7bfd12d4255ca863c30c0a73b752702615ed99e9d45ec64631c075c83` |

## Supplied planes that lean with height

The [inclined overhang study](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/inclined_overhang.md)
uses $x+s z=c$ with the two dyadic leans $s=1/8$ and $s=1/4$.
The line at every registered height lies between the two basin
witnesses and meets the same two transverse sides of the box.
The method receives the equation of each plane.

In coordinates $(y,z)$ on this plane the induced squared distance
is $(\Delta y)^2+W(\Delta z)^2$ with $W=1+s^2$. For a sphere
center $(x_i,y_i,z_i)$ let $d_i=x_i+s z_i-c$. The center projects
to $(y_i,z_i-s d_i/W)$, and the squared section radius is
$(r_i+r_\mathrm{probe})^2-d_i^2/W$. The sweep allows diagonal
weights $D$ and $W$. For two projected centers with difference
$(\Delta y,\Delta z)$, use the metric-orthogonal direction
$(-W\Delta z,D\Delta y)$ to enclose pair intersections. The
vertical extrema and footprint-edge contacts use the same $W$.

Independent sphere-pair quadratics reproduce the three
registered contact bounds for both leans. In the gentler control,
the northern sphere and overhang (source atoms 7 and 17) set the
observed plane reclosure from 2.984915 Å to 3.042000 Å. The
reopening is northern and precedes the southern opening at
3.051661 Å. The original protocol's expected closed slice at
3.046875 Å is preserved with the observed connected slice.

At the diagnostic height 2.929688 Å, each supplied plane has
one gap in the western basin's native sectional piece. All-atom
power-cell checks in the thin slabs corroborate the separation
from the eastern witness for both leans. At 3.0078125 Å the
gentler plane is closed and the steeper control connects the
two witnesses. The independent slab certificates agree with
the native sections at all 14 evaluated heights across the two
models. The full finite DFN also provides a route between the
outer witnesses in each model.

The experiment supports checking basin incidence after an
inclined-plane sweep. With witnesses on opposite sides, a
blocked line across the full footprint rules out horizontal
passage. A free interval on the plane establishes local
clearance. The 2.929688 Å control demonstrates why a detector
must locate that interval in the complete horizontal section
before counting it as basin-to-basin passage. The study retains
the fixed transverse edges of the box.

```bash
python -m devtools.benchlab.inclined_overhang reference "$scratch/reference.json.gz"
python -m devtools.benchlab.inclined_overhang observe "$scratch/python.json.gz" --backend python
python -m devtools.benchlab.inclined_overhang observe "$scratch/rust.json.gz" --backend rust
cmp "$scratch/python.json.gz" "$scratch/rust.json.gz"
```

In `MolI_dev@3.14` on one idle-priority CPU, the independent
reference took 8.29 s. Observations for both leans took 2.54 s
with Python clipping and 2.48 s with Rust clipping. Peak RSS
for each stage was below 160 MiB. The vertical oblique and
staggered controls replayed byte for byte with the weighted sweep.

The scoped checkpoint passed 57 tests, Ruff, mypy and the
Sphinx build. The full suite and Python matrix remain covered by
the regular validation checkpoint.

| Artifact | SHA-256 |
| --- | --- |
| Inclined-column input | `ebcea4aa1e9d3226b8ff7039bbf542d2a1188716632870c77145428f871470e4` |
| Independent reference | `65429ddc82b01421c95beff615ba7dc9669e0009a849998d6937b3401c538e97` |
| Python and Rust observations | `52098d4e915e4f5a8f1d878ec52eca057cae08b7c7a8a26c365aa3d36e74b745` |
| Rust clipping binary | `277930f7bfd12d4255ca863c30c0a73b752702615ed99e9d45ec64631c075c83` |

## Infer the lean and offset in a prescribed direction

The [follow-up in BenchLab](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/inclined_overhang.md#recovering-the-planes-from-the-wall)
withholds $s$ and $c$ in the family $x+s z=c$. It starts with the
positive-area wall sites of the finite DFN component shared by
both basin witnesses. Each distinct-height pair gives
$s=(x_a-x_b)/(z_b-z_a)$ and $c=x_a+s z_a$.
Group identical rational planes and retain those between the
witnesses throughout the height window.

The co-planar wall atoms must cover the entire transverse line
at the window's base. The sweep then includes all probe-expanded
atoms. A qualifying plane has a gap in the shared native
sectional region in at least one sampled event band. A gap that
belongs to just one basin contributes its incidence to the
diagnostics. The search returns all qualifying planes.

The two original inclines, the vertical control and the reserved
wall each have one verified proposal among five. At the base the
four alternatives in each case leave open intervals when tested
with their own support alone. Each accepted plane is supported by
source IDs 5, 6, 7 and 17. The reserved wall places its x-intercept
at 1.25 Å and inclines by $s=-1/8$. The inherited eastern witness
clashed with this wall. Its resolved input uses 3.59375 Å for the
eastern witness, selected by exact steric clearance before running
the inference. The reference checks the sphere contacts and all
five slab queries. Both the steeper and reserved cases show a
line gap that reaches just one of the two basin regions.

The yawed control has eight proposals and no base cover using
co-planar support. It retains a verified finite DFN route. The
results qualify this search in the supplied horizontal direction
and with a base that can be covered by wall sites whose centers
lie exactly on the plane. The [joint search](#infer-yaw-and-lean-together)
extends the first condition to two inferred angles. The
requirement for co-planar support remains in this study.

```bash
python -m devtools.benchlab.inclined_separator reference "$scratch/reference.json.gz"
python -m devtools.benchlab.inclined_separator observe "$scratch/python.json.gz" --backend python
python -m devtools.benchlab.inclined_separator observe "$scratch/rust.json.gz" --backend rust
cmp "$scratch/python.json.gz" "$scratch/rust.json.gz"
```

On one idle-priority CPU in `MolI_dev@3.14`, the independent
reference took 4.81 s. Observations for all five controls took
10.78 s with Python clipping and 9.28 s with Rust clipping, both
below 160 MiB peak RSS. The supplied inclined and yawed studies
replayed byte for byte.

The scoped checkpoint passed 35 tests, Ruff, mypy and the
Sphinx build. The regular validation checkpoint owns the full
suite and the Python matrix.

| Artifact | SHA-256 |
| --- | --- |
| Reserved input | `3f51cc7222b5c0b24a3b18f029dab7e9a8d70ec9e01e0356d4bf64f3bafbcc4b` |
| Independent reference | `ce3fa0a542e9fc3302d97bb95405922c299cca7e61ef454503f40c25596a3aad` |
| Python and Rust observations | `4e5a0c934467606fbdceae8d0891e0b84c18fc88e9a06cb520dafbb7349480e0` |
| Rust clipping binary | `277930f7bfd12d4255ca863c30c0a73b752702615ed99e9d45ec64631c075c83` |

## Infer yaw and lean together

The [spatial separator study](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/spatial_separator.md)
uses triples of positive-area wall atoms to propose exact
planes, canonicalized to $x+b y+s z=c$. The witnesses lie on
opposite sides throughout the search window. Only candidates
that reach both transverse sides of the box over that whole
window enter the sweep. At the lower limit the line must be
covered by the candidate's co-planar wall atoms alone.

The chart uses $u=y+k z$ with $k=bs/(1+b^2)$. Its orthogonal
metric weights are $D=1+b^2$ and $W=1+s^2/(1+b^2)$.
The footprint limits in $u$ are $y_\mathrm{min}+kz$ and
$y_\mathrm{max}+kz$. At an edge the horizontal term in a
circle equation depends affinely on height, so edge-contact
heights come from a quadratic. Pair intersections use the same
metric, with the bounds on $u-kz$ used to test the footprint.
Each gap witness is mapped back into the full horizontal
section before deciding which basins it connects.

Each of the mixed, reserved, pure-yaw and pure-lean controls
returns one verified plane. The mixed case has 41 proposals
and the reserved case has 38. Of these, 13 and 9, respectively,
switch or miss the transverse faces. The other rejected
proposals lack full base coverage. The verified planes use
atom IDs 5, 6, 7 and 17 and reproduce all three independent
sphere contacts and five registered slab states for each
mixed model.

The added diagnostic at 3.056641 Å gives one plane gap
per mixed wall. It belongs to the west basin in the first
and to the east basin in the reserved model. The independent
slab certificate and native section both separate the basin
witnesses. This check is after the first reopening of the
line in both sweeps. Full-height event tracking on the plane
and connectivity in each complete slice have distinct
evidentiary roles.

```bash
python -m devtools.benchlab.spatial_separator reference "$scratch/reference.json.gz"
python -m devtools.benchlab.spatial_separator observe "$scratch/python.json.gz" --backend python
python -m devtools.benchlab.spatial_separator observe "$scratch/rust.json.gz" --backend rust
cmp "$scratch/python.json.gz" "$scratch/rust.json.gz"
```

In `MolI_dev@3.14` on one idle-priority CPU, the independent
reference took 7.13 s. Observations for the four models took
7.43 s with Python clipping and 7.05 s with Rust clipping.
Each stage used less than 160 MiB peak RSS. The earlier
restricted search and centered overhang replayed byte for byte.

The scoped checkpoint passed 39 tests, Ruff, mypy and the Sphinx
build. The regular validation checkpoint covers the full suite
and Python matrix.

| Artifact | SHA-256 |
| --- | --- |
| Mixed-column input | `f474e3def1975caae677dd275c0024a61c59216d1b6b8247d3a8cf1651d30e4` |
| Independent reference | `ed7fbaf0108c8b1033e8fff84767fa925a50bbeaf3c7dc22452015436650ce78` |
| Python and Rust observations | `2f597d50a02c3874b294480fce9636b43ccce1a66b57083ca96cab8f27f82c98` |
| Rust clipping binary | `277930f7bfd12d4255ca863c30c0a73b752702615ed99e9d45ec64631c075c83` |
