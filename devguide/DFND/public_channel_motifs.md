# Infer spatial motifs on a registered Channel

21 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[#37](https://git.uibcdf.org/MolI/topomt/issues/37) ·
[#38](https://git.uibcdf.org/MolI/topomt/issues/38)

The public [Channel motif query](../../docs/content/user/reading_topography.md#find-junctions-and-side-arms)
uses the captured strict geometry and opening ownership. Request it on
the parent feature ID. It records the original probe and frame, equations
of the tested cuts, clipped parts, traversable portal fragments and
original mouths. Optional volume integration uses the same disjoint parts
and original wet-region fractions as the
[supplied-cut evaluator](public_junction_evaluation.md).

## Scope and decisions

| Control | Proposal | Physical check and output |
| --- | --- | --- |
| Y at two probe radii | Fit the checked wall-centered approaches at the deeper and shallower pairs of stations. Test cuts one and two probe radii out along each approach. | Accept only a central piece that holds the fitted center and is directly incident to all three separated original arms. Prefer the supported deeper fit and retain all valid physical extents for it. |
| West and north doglegs and the larger west probe | The turning-route fallback uses strict DFN witnesses and free power-cell vertices. Select vertices by the least maximum terminal-pair detour at each roadmap scale, with a sum of lengths as a secondary criterion. | Check candidate cuts at 0.9375 and 2.8125 Å along the verified routes, the absolute distances used across the three controls. Keep all tied supported proposals at the preferred roadmap scale. |
| Four-way crossing and two linked forks | Use the first graph band with coherent terminal groups, then localize each junction from its exterior approaches. Verify a straight connector when two centers are proposed. | Check every assigned physical piece, original mouth and portal incidence. Return the first passing offset in the sampled range of one to two probe radii at quarter-radius intervals, and keep the other admitted cuts. |
| Blind, returning and opposite single-root branches | Verify a straight through route. Propose lateral cuts using the farthest native witnesses and the hull normal perpendicular to that axis. | All attachments must connect the two-mouth through piece with the same mouthless distal piece. Retain every sampled cut whose area interval can attain the minimum. |
| Filled windows and matched bend | Verify the through route and lateral excursion under the same two-mouth method. | No side motif is returned. With both windows filled, the distal space is a separate Void in the original capture. |

A planar area uses the existing clipped power cells. The first moment
uses a vector divergence field whose outward flux on the exclusion circle
vanishes. The polynomial edge integrals contribute to the connected patch at
their free endpoints. The rounded centroid is a proposed position. Exact
membership and segment-clearance predicates gate its use before any
classification. For three-mouth turning routes, the roadmap is finite and
its edge costs have a fixed dyadic resolution. A route is tested for strict
clearance over its whole segment against the potentially intersecting
expanded atoms, using an exact bounding-box prefilter. The geometric
candidate set and sampled planes determine the described extents.

Junctions, connectors and side arms are **motifs of the Channel** at this
scope. They have recoverable parts and local roles. The crossing and
two-junction results retain their original arm assignments. A reference
with a bent connector, a curved main axis or unrelated additional arms
requires another scientific transfer before making a broader claim.
A separately registered topographic feature needs its own supported
identity and a reproducible relation to the parent.

## Reproduce the qualification

The [public replay driver](../../devtools/benchlab/public_channel_motifs.py)
checks frozen, hash-identified references after computing the live
result. It also verifies that the wet decomposition, dry components and
feature registry retain their original identity. The [public tests](../../tests/test_feature_channel_motifs.py)
check interpretation, unavailable geometry and source attribution.

```bash
python -m devtools.benchlab.public_channel_motifs y235 y235.json.gz
python -m devtools.benchlab.public_channel_motifs paired_channel_junctions paired.json.gz
python -m devtools.benchlab.public_channel_motifs rejoined rejoined.json.gz
```

Run with one worker and bounded library threads in `MolI_dev@3.14`.
Use `--backend rust` to check the strict clipping companion on the same
SciPy/Qhull triangulation. The public calculation obtains its input from the
capture. Only the replay driver reads the frozen verification records.

The [twelve replay receipts](../../docs/content/benchlab/synthetic/branched_tube_y/public_channel_motifs_v1.json.gz)
are byte-identical with either strict clipping backend. They verify
the two Y settings, three doglegs, the crossing and linked pair,
three open side-arm settings and both expected abstentions. Each
computed volume interval overlapped the corresponding stored bound.
The sequential panel including capture and optional volumes took
322 s with Python and 315 s with Rust, with peak RSS at most 302 MiB
per lane. This is the cost of the full panel, with execution limited
to one CPU per backend.

- Panel SHA-256 `b58c046c339dffed57781e2efebc535580eab0e7c3860d3d167755ee4a848604`.
- Rust companion SHA-256 `277930f7bfd12d4255ca863c30c0a73b752702615ed99e9d45ec64631c075c83`.

The focused regression suite passed 94 tests, including the executable
reader example, restored mouth ownership on a renamed parent, an
alternate unit system and input without captured geometry. Ruff, the
selected mypy modules, report indexes and the warning-free Sphinx HTML
build passed. The broader stage 6 qualification retains the full suite
and supported Python matrix.

An isolated Linux/Python 3.14 development wheel from producer
`58db9cf5dbb47552e3fd578805787c40a48f1d29` passed the public Y example
with the four expected extents. The installed import resolved to the
wheel contents, and the embedded version matched the filename and
metadata. The build used versioningit 2.3.0. Its generated version file
was the only changed source in the build clone
(wheel SHA-256 `87beea55e33ddf2b7326980cfdcc30b9b56dd93b5d10c35c2e5f969eef9da7c5`).
