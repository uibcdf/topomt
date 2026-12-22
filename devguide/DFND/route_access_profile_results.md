# Connected access along a supplied route

21 December 2026 · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180)
· [Protocol](route_access_profile_protocol.md)
· [BenchLab](../../docs/content/benchlab/synthetic/local_exits_and_walls.md#compare-windows-along-one-route)

`Topography.get_feature_route_access()` verifies every vertex and segment
of a polyline in the captured strict wet parent. A request reuses the
original support, point ownership and structural shore inventory across its
windows. Each slab has the direction of a straight leg as its normal and
cuts at the specified endpoints. The clear subsegment connects every point
of the interval to its midpoint, so one connected slab evaluation covers
the full interval. Original openings, virtual caps and optional wall and
dry-bank measures refer to the selected piece. An interval whose station
lies on the hull contributes to the unresolved length. Overlapping scopes
remain separate for areas and are merged within each length outcome.

| Control | Intervals checked | Result |
| --- | ---: | --- |
| Four-arm crossing | 2 | The 0.20 Å window reaches two original arms and has 14 wall atoms and three banks. The nested 0.11 Å window reaches both caps with no access to the original hull, with eight wall atoms and two banks. |
| Complete lattice | 3 | At the tangent probe, the two narrower windows each have four disjoint pieces. The widest has one piece reaching 16 openings. No access covers 3.75 Å of the route at the two smaller scales. Access at the larger scale covers 4.375 Å on the same route. |
| Surface groove | 3 | All three adjacent 3 Å windows reach the same upper opening. The independently checked central wall area is 33.04313 Å², with 12 atoms, 14 shores and one bank. |
| Narrow dense tube | 10 | Eight consecutive oblique windows covering 10.15847 Å have no hull access and each reaches both virtual caps. The first and last windows reach the route's different end openings. The full checked polyline is 20.48927 Å long. |

All four captures passed independent exact all-atom segment checks.
The crossing and lattice recover the previously checked opening identities
and clipped partitions. The crossing, the tangent lattice lane and the
central groove also reproduce previously checked wall results. For the
tube, the exact hull intersections of the eight interior slabs stay
inside the independently certified covered band. This rules out an exit
from their selected pieces. New oblique wall areas on the tube are measured
with the native integrator. The comparison checks their reproducibility
across backends. The original wet and dry identities and public registry
keys agree before and after every query.

```bash
python -m devtools.benchlab.route_access_profile "$scratch/python.json.gz" --backend python
python -m devtools.benchlab.route_access_profile "$scratch/rust.json.gz" --backend rust
cmp "$scratch/python.json.gz" "$scratch/rust.json.gz"
```

Run in `MolI_dev@3.14`. The isolated Rust clipping binary had SHA-256
`98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2`.
The replay reads the frozen protocol and earlier evidence by SHA-256.
The two backends produced byte-identical
[archives](../../docs/content/benchlab/synthetic/artifacts/local_exits_v1/route_access_profile_v1.json.gz)
with SHA-256 `0760be7345fa74ba4572aa66bc9a26163d85db34b1229357e728bed799ddcce7`.
With one worker and one numerical thread on Ixtlilton, the four comparisons
took 22.26 s and 319,848 KiB peak RSS in Python and 18.46 s and 313,620 KiB
in Rust. This includes the independent checks. The optional-wall route
queries took 0.21–6.81 s each.

The focused run passed 70 tests on Python 3.14 with both strict backends
available. It covered blocked chords, unavailable stations, duplicate
windows, retraced segments, real Ackredit attribution and the executable
reader example. Ruff, targeted mypy and both offline indexes passed.
The previous connected section panel reproduced its original archive
byte for byte after the shared receiver refactor.

The next route-wide comparison needs an explicit method for choosing
window lengths and assigning terminal portions of openings. Test that
method on withheld geometries before proposing a catalogue rule. The
physical reach of the probe body into dry support remains a separate study.

## Documentation and installed wheel check

For `1b3aedf80a6a65f3c1e60eec2268c2755083a14a`, Sphinx built with warnings
treated as errors. The site check validated 549 HTML pages and 240,249 local
links with notebook execution off. The built route archive matches the
source digest above. Pytest separately ran the new reader example.

The installed wheel recovered 16, 0 and 0 openings across the three lattice
windows, with four wall atoms on the middle lane. It also reproduced the
separated-gates result using the experimental T-Rux receiver and retained
the loaded native binary digest. The changed runtime modules matched the
source bytes. The wheel had SHA-256
`68657917a836b0d31ee1f0303ed0e1ff9ca7329bdec7f531b0179d9a083de5f8`.
Distribution metadata and the installed import both reported
`0.5.0+1083.g1b3aedf8.dirty`. The generated `topomt/_version.py` was the
only changed file in the isolated source checkout after the build.
