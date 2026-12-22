---
summary: Accelerate repeated exact DFND anchor queries on a prepared result.
issue: https://git.uibcdf.org/MolI/topomt/issues/199
status: partial
opened: 2026-12-21
closed:
severity: medium
verification: reproduced
area: [dfnd]
guard: tests/test_dfnd_anchor_index.py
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

The T-Rux locator remains experimental. Reassess its contribution on an
opt-in mesh with a representative mix of exact binary64 user points and
rational internal witnesses. If candidate enumeration is then a substantial
cost, evaluate an optional batch query for intersections with outward
enclosures of rational points. Require a superset of the intersecting closed
cells, stable row IDs, coverage at exact shared boundaries, and separate
setup, footprint and latency measurements. TopoMT can verify its original
rational witnesses against that superset. [T-Rux #2](https://git.uibcdf.org/MolI/trux/issues/2)
and [TopoMT #198](https://git.uibcdf.org/MolI/topomt/issues/198) record the existing
provider and receiving boundaries.

## Acceptance criteria

- Preserve full anchor results, including ambiguous incidences on faces,
  edges and vertices and exact distinctions around tangency.
- Show the contribution of each filter to a complete route query and the
  cost of preparing the corresponding indices.
- Qualify optional use of the provider locator before enabling it for this
  workflow. Require measured additional benefit and agreement against
  exhaustive incidence for the exact input points.
