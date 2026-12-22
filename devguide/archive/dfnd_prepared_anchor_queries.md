---
summary: Accelerate repeated exact DFND anchor queries on a prepared result.
issue: https://git.uibcdf.org/MolI/topomt/issues/199
status: resolved
opened: 2026-12-21
closed: 2026-12-21
severity: medium
verification: reproduced
area: [dfnd]
guard: tests/test_dfnd_anchor_index.py::test_anchor_box_filter_keeps_exact_faces_edges_and_vertices
normative:
blocked_by: []
supersedes: []
---

# Repeated exact anchor queries

## What

Route profiles and section exit queries locate multiple exact points in one
prepared strict result. Reuse tetrahedron bounds and the ProbeAtlas site bins
within that operation. Keep the exhaustive path for a single anchor and for
small prepared meshes.

## How

The tetrahedron bounds use the original binary64 vertices. Conversion to
binary64 is monotone and fixes the interval endpoints, so a rational point
within a closed interval still lies within it after conversion. Rounding may
retain an extra candidate. The original rational point supplies every plane
sign and every exact-zero face throughout the containment check. A point
that overflows binary64 goes through the exhaustive path.

The site bins restrict the fit check to centers that can touch or overlap the
query. The largest expanded radius defines an inclusive box in the atlas
integer coordinates. Query powers then give the exact signs inside that box.
The fit check leaves minimum-power magnitudes to the existing geometric
calculations. Both filters preserve all containing cell IDs, exact boundary
incidences, patch membership and ordering in the returned result.

The prepared lookup is local to a route or section query. Its current
provisional thresholds are 128 tetrahedra for boxes and 96 distinct steric
sites for bins. The thresholds select computational paths with identical
answers. The bins are lazy and belong to the existing atlas. The box
arrays retain 48 bytes per tetrahedron.

## Why

The issue's protein pilot established complete anchor agreement for 3PTB,
2PK4 and `separated_gates`. The receiving study exercises the public route
query with sixteen windows, using regular lattices with 27 and 125 sites.
The 27-site geometry agrees with the frozen BenchLab lattice at 1.875 Å.
The larger lattice extends the same spacing and radii for the timing control.
Each backend compares exhaustive, boxes, bins, both and the default. The
runner requires a matching digest for the full public profile in each case.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m devtools.benchlab.anchor_query_profile
```

Medians of three sequential runs per arm in `MolI_dev@3.14` on one CPU
on Ixtlilton are given in milliseconds. Mesh and public Topography
preparation precede the timed route. The default uses both filters for
450 cells and exhaustive lookup for 60 cells.

| Clipping backend | Tetrahedra | Preparation | Exhaustive route | Default route | Exhaustive anchors | Default anchors | Default box setup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Python | 60 | 172 | 184 | 187 | 72 | 73 | 0 |
| Python | 450 | 1,118 | 1,182 | 1,060 | 212 | 91 | 0.30 |
| Rust | 60 | 140 | 198 | 192 | 78 | 75 | 0 |
| Rust | 450 | 842 | 1,212 | 1,123 | 194 | 64 | 0.32 |

On the larger lattice, boxes alone reduced the summed anchor times to
90 ms with the Python backend and 64 ms with Rust. The bin-only arms took
207 and 197 ms. Each profile evaluated 64 distinct anchors for 450 cells
and 97 for 60 cells. At 450 cells the first anchor including box setup
took 4.24 ms with Python and 2.20 ms with Rust, compared with 5.62 ms
and 3.89 ms under exhaustive lookup. Peak RSS was 188 and 185 thousand
KiB for the full benchmark processes. Both clipping backends returned
identical profile digests for each size. The isolated clipping binary had
SHA-256 `9b250c00b309b999c4c84cae6e409c9fcfd4875c00614ff8859fcc54676f1069`.

The receiving replay on 3PTB used the frozen `CASTp_3.0_server/3ptb.zip`
PDB entry, SHA-256 `c079cac40dc56c2e6d62497ae5db47e2510ea9c91aaa539ee68bf0c93aa41dbb`,
the 1.4 Å probe and Rust clipping. It sampled ten source vertices, ten
region witnesses and eight hull patch witnesses at evenly spaced list
indices, included the binary64 conversions of the eighteen witnesses as
distinct queries, and added a point beyond the coordinate maxima. For
each provider, all 47 answer dictionaries were identical between
exhaustive and filtered lookup. SciPy/Qhull took 3.094 s and 0.625 s for
the respective batches. T-Rux took 2.874 s and 0.412 s. These are per-mesh
comparisons and use the same TopoMT locator in both meshes. The T-Rux
checkout was at `5c0923603fb5a65ac52ec286c014c2513eebf5ec`. The imported
provider was T-Rux 0.1.0 with native SHA-256
`ea659759ac95fde32b956ce48c384f601c42a87a848edbda86aaeca711cb5774`.

The focused suite passed 53 tests covering anchor incidence, section and
route queries, the optional triangulation intake and report consistency.
The published six-case BenchLab window archive reproduced byte for byte
with both clipping backends.
The full suite and matrix remain for the regular validation checkpoint.

## What was refuted

The float64 incidence locator is insufficient for the original internal
witnesses. None of the 956 region witnesses or 141 opening witnesses in the
3PTB pilot are binary64 values. The rational carrier predicates remain in
TopoMT. In the small separated-gates pilot, an exhaustive scan also beat
the box-filter variant.

## Scope and exclusions

The one-CPU receiving check uses the same public `get_feature_route_access`
workflow and the same opt-in symbolic T-Rux mesh in both arms. The 125-site
lattice has 384 tetrahedra on that provider. The route has binary64 user
vertices and sixteen windows, eight with dyadic parameters and eight with
denominator 33. The experimental arm uses `locate_incident` for exactly
representable points and the current conservative boxes for rational
points. Both arms use the existing exact fit, plane and ownership predicates.

All 124 anchor dictionaries and the complete public profile matched. The
49 eligible profile anchors and 11 additional controls matched exhaustive
carrier IDs, exact-zero faces, and hull status. Controls include source
vertices and one exterior point. The profile digests also match between the
Python and Rust clipping backends.

| Clipping backend | Filters, profile median | With locator, profile median | Median paired saving | Locator faster |
| --- | ---: | ---: | ---: | ---: |
| Python | 1,236 ms | 1,261 ms | −19.5 ms | 3 of 9 |
| Rust | 1,138 ms | 1,151 ms | −12.7 ms | 4 of 9 |

On the same prepared mesh one eligible anchor took 0.85 to 0.76 ms with
Python clipping and 0.85 to 0.74 ms with Rust clipping. All eligible
anchors together took 83 ms in the Python baseline and 48 ms in the Rust
baseline, so their entire cost accounts for only about 7% and 4% of the
respective complete profiles. Requesting the locator kept triangulation
times around 52–54 ms and retained 15,288 bytes. Mapping its rows once cost
about 1.2 ms and retained 3,072 bytes. The environment was `MolI_dev@3.14`
with T-Rux 0.1.0 native SHA-256
`ea659759ac95fde32b956ce48c384f601c42a87a848edbda86aaeca711cb5774`.
The isolated Rust clipping build had SHA-256
`9b250c00b309b999c4c84cae6e409c9fcfd4875c00614ff8859fcc54676f1069`.
The [timing record](../evidence/trux_anchor_route_profile_2026_12_21.json)
includes all paired measurements and the common public result digest.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m devtools.benchlab.trux_anchor_profile --repeats 9
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m devtools.benchlab.trux_anchor_profile --backend rust --repeats 9
```

Keep the delivered boxes and atom bins for this workflow. The experiment
qualifies the provider's incidence contract for the measured inputs and
leaves the locator available for separate investigation of workloads with
more binary64 queries. A conservative box candidate primitive remains
conditional on an independently measured provider-side bottleneck.
[T-Rux #2](https://git.uibcdf.org/MolI/trux/issues/2) and
[TopoMT #198](https://git.uibcdf.org/MolI/topomt/issues/198) record the
provider and receiving boundaries.

## Acceptance criteria

- Preserve full anchor results, including ambiguous incidences on faces,
  edges and vertices and exact distinctions around tangency.
- Show the contribution of each filter to a complete route query and the
  cost of preparing the corresponding indices.
- Qualify optional use of the provider locator before enabling it for this
  workflow. Require measured additional benefit and agreement against
  exhaustive incidence for the exact input points.
