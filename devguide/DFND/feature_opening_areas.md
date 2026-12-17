# Free area of a wet feature's exterior openings

**Step 2b · 17 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180),
[#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
[#179](https://git.uibcdf.org/MolI/topomt/issues/179).** Baseline
`c8a0e40d`. Use the [structural contacts](strict_contact_contract.md)
and the [planar open boundary](opening_shape.md#why-two-different-areas).
Fix these checks before writing the reader.

## Protocol

Use the original [molecular inputs](../../devtools/benchlab/wet_feature_baseline.py)
including all atoms and frame zero. Keep elemental vdW radii, nm, ps,
radians, `shared_faces`, `positive_area`, no size filter and one worker.
Verify topology separately on the exact received steric model. Bind each
hull patch to its original source triangle, incident local region, free
witness, physical opening and owning parent. A mouth ID is optional.
Exclude every interior crossing and seam. Keep a true enclosed zero
distinct from missing support and insufficient numerical precision.

The [reference integrator](../../devtools/benchlab/crossing_area.py)
gave the following values before implementation. Use the complete
rational bounds in the tests. The frozen digest covers the sorted
tuples of source indices, exact witness strings and both rational
area endpoints for every hull patch. Require overlap patch by patch,
by opening and by parent. Check the sum across all parents once.
For a positive free patch, opening or parent total require a strictly
positive lower endpoint and width at most 1e-12 nm², including public
binary64 conversion. Reject missing or exchanged support.

| Case | Probe (Å) | Hull patches | Physical openings | Expected free area per opening (Å²) |
| --- | ---: | ---: | ---: | ---: |
| Separated gates | 1.0 | 8 | 1 | 71.83978640418644 |
| Separated gates | 1.4 | 12 | 2 | 26.02433771294158 |
| Regular tetrahedron | 1.2 | 4 | 4 | 0.141895653956576 |
| Regular tetrahedron | 1.4 | 0 | 0 | Enclosed, zero total |

Use both graph backends on these profiles. Replay the six [archived
well, groove and tube inputs](../../tests/test_opening_shape.py)
against their original opening integrals and the independent partition
of the hull by three-dimensional power cells. The flux identities in
these comparisons are related. Include a disjoint-sector control with
a known exact area and an interior disk from an atom outside the
triangle. Exercise changes of display units, renamed mouths, attribution
and incomplete inputs. Stop for discussion on a scientific disagreement
before changing detection, classification or original evidence.

Use one low-priority CPU and one numerical thread, with 4 GiB address
space, 120 CPU seconds and 135 wall seconds per process on Ixtlilton.
Measure on demand separately from graph construction.

## What is measured

Call `topo.get_feature_opening_areas(feature_id)` for a captured
`shared_faces` parent. The [reader](../../topomt/dfnd/opening_areas.py)
retains the frame, query, mesh, finite component, probe and existing
opening IDs. In the [example](../../docs/content/user/reading_topography.md#how-much-of-the-boundary-is-open)
the two pockets each receive six free patches. They use different
parts of four common triangles. Internal crossings carry no exterior
area. A registered mouth is useful for navigation. Its absence does
not change the physical openings. Both the strict `Mouth.area` and
the detector's original carrier records remain unchanged.

Start with the strict mesh. Count incidences by face ID on solid
tetrahedra, excluding flat rows. A face with two solid incidences
is internal. For every unpaired face of the selected carriers, test
that all atomic centers lie on the inner side or on the face plane
using exact signs. Different diagonals on the two sides of a common
surface also give unpaired triangles. These fail the plane test.
This avoids reconstructing every interior polygon in a valid captured
mesh. The [full inventory](strict_contact_contract.md) remains the
reference for structural geometry.

Reconstruct the planar power partition of each candidate hull face,
including those with no recorded exit. Check the number and ordered
witnesses of all free patches before selecting the parent. An ambiguous
carrier requires exact local point location on the original support.
Check patch membership against both the opening table and the parent.
A sealed parent has no free hull patch and exact zero total. No missing
member, inverted assignment or unresolved numerical estimate can stand
in for that observation.

## Integral on a triangle

The [native implementation](../../topomt/dfnd/core/opening_area.py)
clips by minimum power over the selected atoms. On one power cell
project the winning center onto the plane. Write $u$ for position
in the plane relative to that projection, $h$ for the signed distance
to the plane and $D=\max(0,(R+p)^2-h^2)$ for the squared disk radius.
The planar field

$$F(u)=u(1-D/|u|^2)_+/2$$

has divergence one outside the disk and vanishes at its circle.
For $D=0$ extend it by continuity. Integrate the boundary flux
directly over oriented polygon edges. The developer reference
instead partitions each polygon into triangles. Both calculations
use the same divergence identity.

For an oriented edge $y+t e$ relative to the atom center with
consistent normal $N$, define

```text
a = e·e          v = y·e + at         q = v²
β = (y × e)·N    s² = β²/(N·N)        q0 = max(0, a D - s²)
P(q) = (sqrt(q s² / a²) - D atan(sqrt(q / s²))) / 2
```

Skip zero $\beta$. For $q>q_0$ credit the endpoint's region with
$\sigma\,\mathrm{sign}(v\beta)[P(q)-P(q_0)]$, with $\sigma=-1$
at the start and $+1$ at the end. Along each monotone radial branch
the free segment reaches that endpoint. Retain separate labels at
tangency even though the excluded point has zero area. Check planar
coverage by exact projected area. A bisector coincident with the
triangle plane can give duplicate cells with the same disk. Count
the polygon once.

Use [outward roots and angles](feature_center_volume.md#implementation-and-arithmetic)
with 192 binary fractional places. Add signed contributions to each
patch and aggregate bounds before public conversion. The total,
openings and individual patches each have their own status. A positive
patch with nonpositive upper bound contradicts the support. A lower
bound reaching zero or excessive width gives `unresolved` with no
point estimate. Bounds describe the received model in nm² before
display conversion.

## Results and limits

All four rows of the protocol passed with Python and Rust networks.
The on-demand integration is Python on both routes. At 1.4 Å the two
gate pockets account for 52.048675 Å² together. At 1.2 Å the regular
tetrahedron has 0.567583 Å² over four physical openings with no
registered mouths. Replaying all six archived well, groove and tube
inputs with Python matched individual patch and opening intervals
and the 3D hull totals. The [tests](../../tests/test_feature_opening_areas.py)
also compare the exterior triangles and summed area before and after
crossing the diagonals of the internal square of two pyramids.

Independent checks use an equilateral tetrahedron with nonconsecutive
source IDs, a right triangle with an additional disk from an off-plane
site and two disconnected regions separated by exact tangency.
In the last case the triangle has vertices $(0,0),(1,-1),(1,1)$ nm.
The origin disk radius is 1 nm and the other two are 1/8 nm.
The area on each side is $(1-65\pi/256)/2$ nm². These analytic checks
are separate from reference implementation agreement. They do not
validate accuracy on proteins or infer a transport rate.

## Cost of the exterior filter

On Ixtlilton, Xeon E5-2630 v4, MolI_dev@3.14, Python 3.14.10,
query with one worker using the locked offline Rust companion.
On each fixed graph time the first registered parent. Alternate
the order of two methods each round for five rounds. Compare
`_exterior_faces` with selecting the same carriers from the hull
returned by `_solid_cells`. Use the same integration and output
checks. Require matching area, bounds, patches and openings.
Exclude the first pair and take medians over the remaining four.
All times below are ms for the complete optional query.

| Input and probe (Å) | Full inventory CPU | Selected faces CPU | Full inventory elapsed | Selected faces elapsed |
| --- | ---: | ---: | ---: | ---: |
| Gates 1.0 | 25.20 | 23.68 | 49.32 | 49.06 |
| Gates 1.4 | 22.09 | 22.70 | 44.19 | 45.71 |
| Tetrahedron 1.2 | 14.01 | 13.80 | 27.37 | 27.36 |
| Tetrahedron 1.4 | 1.50 | 1.46 | 3.04 | 2.98 |
| Dense narrow tube 1.4 | 95.79 | 80.78 | 193.60 | 161.65 |
| Surface groove 1.4 | 299.53 | 197.09 | 449.84 | 220.29 |

One pinned CPU, 17.49 s elapsed and 316580 KiB peak RSS for the
process including graph construction. Contention affects elapsed
time. The filter reduced CPU time on the tube and groove. The small
inputs give no consistent speed advantage. The reader still checks
query-wide incidence and tests support planes against all sites.
No persistent cache or change in the default graph construction
was introduced.

## Reproduction

On 17 December 2026 the four serial source groups below passed 38, 29,
55 and 18 tests respectively. Use the offline Rust companion built from
the locked source, the editable checkout and the limits in the protocol.
Keep temporary build and test directories outside the source tree.

```bash
python -m pytest --noconftest --receptor=llm tests/test_feature_opening_areas.py tests/test_feature_face_contacts.py tests/test_reading_topography.py
python -m pytest --noconftest --receptor=llm tests/test_opening_shape.py tests/test_opening_bands.py tests/test_crossing_area.py
python -m pytest --noconftest --receptor=llm tests/test_dfnd_documentation.py tests/test_dfnd_contact_controls.py tests/test_feature_depth_profile.py
python -m pytest --noconftest --receptor=llm tests/test_comparative_findings.py tests/test_reporting_protocol.py tests/test_public_projection_audit.py
```

Ruff checks and formatting, targeted mypy and the serial offline Sphinx
HTML build with warnings as errors passed. Notebook execution was off.
The full test suite, installed artifact and platform matrix remain for
the regular validation checkpoint.
