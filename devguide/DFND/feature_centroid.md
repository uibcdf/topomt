# Centroid and free probe position on a wet feature

**Step 2b · 17 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179),
[#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
[#38](https://git.uibcdf.org/MolI/topomt/issues/38).** Baseline
`cd474485`. Continue the [center volume](feature_center_volume.md)
with these checks fixed before implementing the option.

## Acceptance

Keep the same uniform center measure and the captured frame. Sum
signed first moments in nm⁴ on disjoint local regions before dividing
by the total volume. Use the [shape budgets](shape_protocol.md).
Require widths at most 1e-12 in nm³ and nm⁴ and 1e-9 nm per
coordinate, including outward binary64 conversion for public results.
Unresolved volume or insufficient precision must never produce a
usable centroid. Test the **entire** coordinate enclosure for fit,
hull containment and ownership. Also supply an original, independently
located free witness for the parent, even when the mean is blocked.
Leave default volume results and detector decisions unchanged.

Use the [bound archive identities](../../tests/test_shape_study.py)
and the following supports. Match each original query or check the
physical input and region assignment when dry grouping differs.
Do not adjust a reference after seeing the result.

* Separated gates, 1.0 and 1.4 Å. Repeat the volume protocol with
  both graph backends when available. Match all three signed moments
  per local region and the whole parent centroid. The open parent
  should have a blocked centroid and the two pockets should have
  distinct free centroids. Check alternate units, attribution and
  the opt-in boundary.
* Island at 1.4 and 2.2 Å. Replay both original Python graphs on
  the fixed 244-facet hull. Expect one enclosed parent and a blocked
  centroid at each radius. Require overlap with the archived whole
  volume and centroid, the original free witness and its checked
  membership. On the flattened void, match each of two free centroids
  at 1.4 Å and retain the empty result at 2.2 Å. Keep the blocked
  mean of the union distinct from the two parents.
* Staggered chamber. On the original tight and wide graphs, compare
  the native regional integrals with each of the nine fixed boxes,
  then recombine all 20 recorded supports per graph. Match all 40
  corrected locations in the [seam study](shape_measurements.md#check-the-union-before-judging-the-centroid).
  Keep the 2⁻¹¹⁰ nm gap and partial strip negative controls. These
  fixed cuts exercise the arithmetic and remain developer controls.
* Include an independent case with an analytically known centroid,
  contact, partial clearance, a different component and inadequate
  precision. Stop for discussion on a scientific conflict.

Run directly on one CPU and one thread on Ixtlilton. Start with
the small graphs. Use 4 GiB address space, 120 CPU seconds and
135 wall seconds per process. Separate island radii if necessary.
Record observed cost and limits. Preserve all original evidence.

## Calculation

Use `topo.get_feature_center_volume(fid, include_centroid=True)`.
The [user example](../../docs/content/user/reading_topography.md#can-i-place-the-probe-at-the-centroid)
compares both gate profiles. The option adds one `centroid` entry to the
parent. The original regional volume records, public feature identity
and attribution boundary remain unchanged. No centroid is computed in
the default query.

The [integrator](../../topomt/dfnd/core/region_volume.py) uses the same
local ownership and exact free edge cuts as the volume. On a clipped
power cell owned by site $c$ of expanded radius $R$, put
$p=(|x-c|^2-R^2)_+/2$. On the free set $\nabla p=x-c$. The first moment
of one free piece with volume $V_i$ is therefore

$$M_i = c V_i + \int_{\partial i} p n\,dA.$$

The spherical part vanishes. A useful simplification applies before
normalization. The same positive power occurs on both sides of an
internal bisector, with opposite outward normals. Its free portion
belongs to one local region. Discard those paired terms and retain
all original carrier planes, even a plane through the site. The
separate volume flux still uses **all** power facets.

Use the [planar integral](local_moments.md#reduce-the-planar-integrals-to-edges)
and the [volume edge notation](feature_center_volume.md#implementation-and-arithmetic).
Set $k=H-R^2$. With the sign of $v$ applied separately, the scalar
primitive multiplied by eight is

```text
J(q) = sqrt(q) (D + 2k + q/(3a)) / a
     + (k < 0 ? k² atan(sqrt(q/(aD))) / sqrt(aD) : 0).
```

At each free endpoint add the difference from the same cut as in
the volume integral, multiplied by the endpoint sign, sign of $v$
and $\beta N/(8 |N|^2)$. Radial edges have zero coefficient. Round
outwards after the signed vector multiplication. Aggregate each
coordinate before normalizing. The [reader](../../topomt/dfnd/feature_volume.py)
uses both endpoints of the positive denominator and the signed
numerator to bound their ratio.

## Position checks

A bounded coordinate is a statement about precision. To certify
membership, compare the nearest and farthest squared distances of the
outward box to every expanded site in exact lattice coordinates. Full
coverage by one closed ball gives `blocked`. Partial uncertainty
gives `unresolved` unless another ball proves blockage. To certify
fit, all distances must be strictly clear and all eight corners
must belong to the convex atomic-center hull. Then the entire box
is connected and free. Resolve its midpoint on every incident
carrier. A unique owner determines `free` or `other_component`.
Ambiguous ownership remains unresolved. No center coordinate is
issued when the numerical budget fails.

The lowest region ID gives a reproducible witness within this result.
Its membership was checked during local integration. The tests also
replay its exact rational nm position with the anchor locator. It
does not optimize clearance or track identity between queries.
For a nonconvex union of selected boxes the hull argument alone is
insufficient. The developer checks additionally cover each centroid
enclosure by [closed slabs](shape_measurements.md#check-the-union-before-judging-the-centroid).

## Results

The [tests](../../tests/test_feature_centroid.py) recover the following
positions on the original inputs. Displayed coordinates are in Å and
volumes in Å³. The island rows use the rounded archived enclosures
checked against the new result.

| Support | Probe (Å) | Volume | Centroid (Å) | Location |
| --- | ---: | ---: | --- | --- |
| Connected gates | 1.0 | 43.118894 | (0, 0, 0) | blocked |
| POC-1 | 1.4 | 15.988678 | (3.76624, 0, 0) | free |
| POC-2 | 1.4 | 15.988678 | (−3.76624, 0, 0) | free |
| Island void | 1.4 | 1468.493793 | (0.01420, 0.00190, −0.00441) | blocked |
| Island void | 2.2 | 470.612019 | (0.00214, −0.01148, 0.05633) | blocked |

On both island profiles the original node 0 witness near
(−1.92546, 1.34291, 6.61374) Å is free. The flattened void has two
individual free centroids at 1.4 Å and no remaining fit at 2.2 Å.
The union of the two 1.4 Å components has a blocked mean. The chamber
checks exhaust the local IDs once across nine boxes per model. They
recover the direct signed integrals and all 40 existing support
locations. Four enclosures cross box seams. The negative controls
in [test_shape_bounds](../../tests/test_shape_bounds.py) retain the
narrow gap. Box assignments and disconnected unions are study inputs,
outside the public parent query.

The archived integrals use related flux identities. As an independent
analytic check, take a regular tetrahedron centered at $(1,-2,3)$ nm
with the four sign triples of product +1 as vertex offsets in nm.
Remove four equal corner sectors of expanded radius 1/8 nm. Symmetry
leaves the centroid at the original center. Remove an additional
interior ball of radius 1/4 nm displaced by $d=(1/4,-1/8,1/16)$ nm.
The centroid shifts by $-d V_{ball}/V_{remaining}$. The public bounds
contain that prediction in all three coordinates.

## Resources and reproduction

Ixtlilton, MolI_dev@3.14, Python 3.14.10, Xeon E5-2630 v4. With a
locked offline Rust graph and the Python integrator, alternate
ordinary and centroid reads four times on each gate parent. Use
`perf_counter` and take the median of the last three readings per
option. The 1 Å parent took 62.60 and 106.34 ms respectively. At
1.4 Å the two pockets took 47.81 and 48.68 ms for volume alone,
82.91 and 82.40 ms with centroid. Each island test used a Python
graph. End-to-end testing including the input check, query and
anchor took 42.29 and 39.34 s with peaks of 309604 and 309576 KiB
respectively. These are measurements on a shared machine.

The following source checks passed on one CPU. Run the two island
tests separately with the Python graph. The remaining groups use
the temporary compiled companion where applicable.

```bash
python -m pytest --noconftest --receptor=llm tests/test_feature_centroid.py -k 'island and 1.4'
python -m pytest --noconftest --receptor=llm tests/test_feature_centroid.py -k 'island and 2.2'
python -m pytest --noconftest --receptor=llm tests/test_feature_centroid.py tests/test_feature_center_volume.py -k "not island"
python -m pytest --noconftest --receptor=llm tests/test_shape_bounds.py tests/test_shape_study.py tests/test_regional_moments.py
python -m pytest --noconftest --receptor=llm tests/test_reading_topography.py tests/test_dfnd_documentation.py tests/test_dfnd_anchor.py tests/test_feature_face_contacts.py
python -m pytest --noconftest --receptor=llm tests/test_comparative_findings.py tests/test_reporting_protocol.py tests/test_public_projection_audit.py
```

These checks cover 114 tests, including the reader examples. Ruff,
targeted mypy, offline registers and a single-worker HTML build
with warnings as errors passed. The build used existing offline
documentation extensions with notebook execution off. The full
suite, installed artifact and platform matrix remain at the usual
qualification checkpoint. Both physical balances and wall and
opening areas remain open in [step 2b](wet_feature_delivery.md#2b-measure-the-selected-support).
