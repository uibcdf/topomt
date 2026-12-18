# How much of a feature's shore can the probe cover?

**18 December 2026 · Step 2c · [#180](https://git.uibcdf.org/MolI/topomt/issues/180)
and [#37](https://git.uibcdf.org/MolI/topomt/issues/37).** Start at
`70d18942` with the [single polygon](feature_shore_areas.md) and
[component reach](feature_shore_reach.md) controls.

## Acceptance protocol

* Ask `topo.get_feature_shore_coverage(feature_id)` for the structural
  shore area of one registered finite wet parent and its coverage
  by the probe body, in nm². Fix the captured positive-radius
  `shared_faces` query and mesh. The targets are the positive-area
  wet–dry polygons incident on that parent. A carrier can be sealed,
  supply several regions, or belong to two parents. Include a polygon
  once within the query. The two parents remain separate queries.
  No new feature, graph edge, contact label or relation follows.
* On each polygon, bound the local and remote coverage, their union,
  their intersection and each exclusive portion. Keep the contact ID,
  carriers, polygon and contributing source support. Compare the
  one-polygon reader at the same budgets. Test the exclusive areas
  on disks with known intersection. Require exact zero for empty
  support and threshold contact. Check the sealed, remote-only, split
  and retriangulation controls before the molecular inputs.
* Sum bounds before outward conversion. Apply an optional full width
  to each individual and aggregate record independently. Keep a missed
  width distinct from an interval which cannot decide positive reach.
  Check nonstandard application units, invalid support, optional credit
  and no changes to the registered features.
* Reuse the four groove and tube captures. Check each polygon against
  the [reference reach decisions](feature_shore_reach.md#results-on-the-received-models)
  by both carrier IDs and vertices. Separate numerical uncertainty
  from contradictions. Verify archived areas on the two measured
  polygons. Stop for discussion on scientific conflict. These
  observations do not certify general area precision.
* Work serially, using one CPU at idle priority, single-threaded
  numerical libraries and a disposable offline Rust build. Start on
  small controls, then one profile at a time. Check the 4 GiB address
  space, 120 CPU seconds and 135 elapsed seconds limits per check.

## What is being summed?

Follow [the executed example](../../docs/content/user/reading_topography.md#how-much-surface-would-a-local-calculation-miss)
and [the measurement contract](../../docs/content/dfnd/measurements.md#coverage-across-the-shores-of-one-feature).
The [reader](../../topomt/dfnd/shore_areas.py) uses the parent's
checked contact inventory. Common subdivisions handle different
triangulations on opposite sides. The whole-feature route also checks
a single solid cover of the hull before summing. Flat rows supply no
extra surface. Distinct polygons can meet on edges or vertices, which
have zero area. Two shores against one dry tetrahedron both contribute
area even though their dry target contributes only once to a volume.

Write $L_P$ for the patch of polygon $P$ swept from all the parent's
regions in its neighboring wet cell and $R_P$ for the patch swept from
the rest of the same parent. A region can be local on one polygon and
remote on the next. For this **one parent** report the sum over $P$
of the following areas, keeping each individual record.

| Key | Area on polygon $P$ |
| --- | --- |
| `total` | The full structural polygon |
| `local`, `remote` | $L_P$, $R_P$ respectively |
| `union`, `overlap` | $L_P\cup R_P$, $L_P\cap R_P$ respectively |
| `local_only`, `remote_only` | $L_P\setminus R_P$, $R_P\setminus L_P$ respectively |

`remote_only` is what restricting center positions to the incident
carrier would miss. This includes any extra patch on a polygon already
reached locally. The sum over polygons **without** a local hit answers
a narrower question. Summing area reports over parents can duplicate
a polygon. Contact with a particular atom requires a separate test.

## Work and precision

Use one power partition per selected carrier. A carrier box, then a
[region enclosure and separating projection](feature_shore_reach.md#filtering-remote-sources)
can prune targets. A survivor receives the same strict exclusion test
as the [single polygon](feature_shore_areas.md). Preserve inconclusive
sources. When several polygons need the same source, reuse its
enclosure tree. For a single polygon, prune distant branches while
building the tree. Source IDs and carrier support identify eligible
positions. A list of eligible sources makes no assertion about which
ones contribute positive area.

Use the [common subdivision](../../topomt/dfnd/core/shore_area.py)
for all coverage flags. On each triangle let the definitely covered
and possibly covered sets for the two groups be $L^-,L^+,R^-,R^+$.
The local exclusive patch contains $L^-\setminus R^+$ and is contained
in $L^+\setminus R^-$. Reverse the roles for the remote exclusive
patch. This retains the spatial pairing of the two tests. A lower bound
on an exclusive area can be positive even if subtracting an upper
bound for overlap from a lower bound for coverage gives zero or less.

Accumulate rational endpoints before rounding outwards to nm².
The optional `max_width` applies separately to each returned interval.
A satisfied request for every polygon can still miss the width on the
sum. A missed request gives `unresolved` and preserves the bounds.
An interval from zero to a positive value leaves reach undecided even
when the width passes. A positive lower bound proves reach. With no
requested width, only exact records have a point value.

With `refine_depth` above `depth`, rerun the triangle subdivision on
polygons whose local, remote or shared interval still spans zero and
positive values. Keep the original source trees. A union undecided
at the first pass also has at least one undecided source group. Width
and exclusive area uncertainties alone trigger no additional work.
`refined` holds the repeated contact IDs. The per-polygon `depth`
and `leaves` describe the final partition, with `leaves` summed at
the top level. `undecided` lists remaining ambiguous unions only.
Omitting `refine_depth` keeps the original depth throughout.

## Results on synthetic controls

The [tests](../../tests/test_feature_shore_coverage.py) cover empty
support, a sealed wet cell, limiting tangency, independent owners of
split carriers, two shores incident on the same dry cell, a remote-only
polygon, non-default units, width failure on the sum and optional
attribution. The [planar disks](../../tests/test_feature_shore_areas.py)
check both exclusive areas against analytic intersections. An interior
disk of the smaller radius contributes exactly zero outside the larger
concentric disk. The two incident polygons of the asymmetric control
are both retained and agree with individual queries.

The [three tilings](strict_contact_contract.md#what-survives-retriangulation)
exercise both graph backends. Per parent the structural shore areas
are $4\sqrt{2}$, $2\sqrt{2}+1$ and zero nm² respectively. On the
crossed mesh each parent sees one unit triangle on the square base and
the same sloping face. Only half the dry base triangle belongs to
each parent. The carrier and the contact polygon have different roles.

## Passage replay

The four inputs use the [received molecular models](feature_shore_reach.md#results-on-the-received-models),
Python graph backend, one worker and `positive_area` dry adjacency.
Run `get_feature_shore_coverage(fid, refine_depth=17)` at the default
depth 12 and source depth 0. Areas below are in Å², with total areas
rounded to the nearest 0.01 and intervals rounded outwards. The final
column is a lower bound for extra area on polygons with a positive
local lower bound.

| Case and probe | Total | Union | Overlap | Remote only | Of which on locally reached polygons, at least |
| --- | ---: | ---: | ---: | ---: | ---: |
| Groove 1.4 Å | 522.05 | [65.49, 82.32] | [38.53, 44.75] | [15.24, 28.00] | 13.46 |
| Groove 2.2 Å | 452.97 | [166.40, 181.62] | [144.07, 153.21] | [14.06, 30.48] | 12.93 |
| Tube 1.4 Å | 556.97 | [119.16, 133.14] | [104.96, 116.28] | [3.89, 14.99] | 1.78 |
| Tube 1.2 Å | 552.71 | [82.24, 94.04] | [65.07, 73.80] | [5.42, 14.34] | 3.94 |

There are **279 polygon observations across the four queries**.
The regression matches the independent local decision digests and
the exact sets of 22 additional interface IDs. The only polygon with
two incident regions gets a separate check of both local decisions.
Of 151 reached polygons, all 127 reached both ways have positive
overlap, consistent with the [shared placements](feature_shore_reach.md).
On the two [measured faces](feature_shore_areas.md#results-and-cost)
the union bounds reproduce the earlier depth-12 results.
The reference checks existence on the panel. It does not provide a
second quantitative determination of the aggregate areas.

At 1.2 Å in the tube, depth 12 leaves three undecided unions and an
additional uncertain overlap. Contact IDs 13, 240, 337 and 672 map
to dry interface IDs 3, 29, 37 and 63 on this capture. With the
selective pass, both 3 and 63 have positive overlap, while 29 and
37 have positive remote area and zero local area. No undecided union
remains. The four profiles still have uncertain exclusive patches.
The total area intervals can be wide. Changing probe radius also
changes the set of shores.

| Case and probe | Reached | Shared | Refined | Final triangles | Wall seconds | CPU seconds | Process peak KiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Groove 1.4 Å | 22 / 74 | 13 | 0 | 9,977 | 16.22 | 16.10 | 340,868 |
| Groove 2.2 Å | 30 / 46 | 27 | 0 | 11,932 | 19.34 | 19.19 | 340,868 |
| Tube 1.4 Å | 52 / 76 | 46 | 0 | 17,199 | 74.26 | 73.86 | 327,488 |
| Tube 1.2 Å | 47 / 83 | 41 | 4 | 18,055 | 76.11 | 75.92 | 326,192 |

Times cover the optional measurement on a captured result. Peak RSS
includes preparation and pytest. Both groove queries share one process.
One run on a shared host gives no speed guarantee. The measurement
adds no work to ordinary detection. Cost depends on candidate pairs,
source refinement and unresolved triangles. Keep the two tube runs
separate under the limits above.

## Reproduction and handoff

Use `MolI_dev@3.14` with the locked offline Rust companion and the
limits above. Run each selection separately. The eight selections
passed 33, 2, 2, 1, 1, 25, 31 and 24 tests respectively. The frozen
area tests print time, triangle counts, refined IDs and area endpoints
in Å². The aggregate earns one component-analysis credit regardless
of the number of polygons or extra passes.

```bash
python -m pytest --noconftest --receptor=llm tests/test_feature_shore_coverage.py tests/test_feature_shore_areas.py tests/test_feature_shore_reach.py -k 'not frozen'
python -m pytest --noconftest --receptor=llm tests/test_feature_shore_areas.py -k frozen
python -m pytest --noconftest -s tests/test_feature_shore_coverage.py -k 'frozen and groove'
python -m pytest --noconftest -s tests/test_feature_shore_coverage.py -k 'frozen and tube and 1.4'
python -m pytest --noconftest -s tests/test_feature_shore_coverage.py -k 'frozen and tube and 1.2'
python -m pytest --noconftest --receptor=llm tests/test_feature_past_beach_volume.py tests/test_swept_volume.py -k 'not frozen'
python -m pytest --noconftest --receptor=llm tests/test_reading_topography.py tests/test_feature_face_contacts.py tests/test_feature_depth_profile.py
python -m pytest --noconftest --receptor=llm tests/test_comparative_findings.py tests/test_reporting_protocol.py tests/test_public_projection_audit.py tests/test_dfnd_documentation.py
```

Ruff, targeted mypy, typed public examples and the single-worker Sphinx
HTML build passed. The build used warnings as errors, notebook execution
disabled and temporary paths to missing documentation packages in
`topomt-dev` on Python 3.14. Retire those links with the task-local
builds and caches after checking the site. Full-suite, notebook replay,
installed-package and platform checks remain with the regular validation
checkpoint.

Step 2c has passed its selected synthetic controls. Carry the width
and mesh limitations into [step 2d](wet_feature_delivery.md#2d-attribute-the-boundary).
The [three atom controls](wet_feature_delivery.md#evidence-and-compatibility)
test a different question. A swept planar patch alone cannot supply the
atom identity, contact dimension or contact point.
