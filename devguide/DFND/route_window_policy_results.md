# Scale and terminal roles for bounded route access

21 December 2026 · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180)
· [Frozen protocol](route_window_policy_protocol.md), commit `ab108688`
· [BenchLab panel](../../docs/content/benchlab/synthetic/local_exits_and_walls.md#how-does-the-window-size-affect-escape)

Use one probe diameter as the primary reporting scale for a window around
a declared station. Preserve the fixed 3 Å result and the two-diameter
result when either differs. In all cases keep the normal, requested and
effective caps, and the probe radius. Window scale is part of the physical
question. A wider window can include a route that turns into a
side branch or that first travels along the chosen path. This comparison
does not select a route, infer a segment boundary or assign a family.

| Station and probe | Fixed 3 Å | One probe diameter | Two probe diameters |
| --- | --- | --- | --- |
| Dense tube, center, 1.4 Å | No hull access | No hull access | No hull access |
| Surface groove, center, 1.4 Å | Lateral access | Lateral access | Lateral access |
| Four-arm crossing, near the junction, 0.9375 Å | Lateral access | Lateral access | Lateral access |
| Complete cubic lattice, center, 1.875 Å | No hull access | No hull access | Lateral access |
| Complete cubic lattice, near an end, 0.625 Å | Lateral and terminal access | Lateral and terminal access | Lateral and terminal access |
| Reserved rectangular lattice, center, 1.25 Å | Lateral access | No hull access | Lateral access |

The rectangular transfer compares 3 Å, 2.5 Å and 5 Å windows over the
same station and route. Coverage of all four side faces in the 2.5 Å
window follows from an exact squared clearance bound. The two larger
windows contain a checked two-leg path to the side. The scale discrepancy
persists on a geometry selected after the window convention was fixed.
[Independent barrier and path](rectangular_window_reference.md)

The tube windows all lie in the original continuously covered hull band.
The groove uses a verified upward segment. In the crossing, the original
0.11 Å window still blocks lateral access and the original 0.20 Å window
reaches the two side arms. The three prescribed scales all contain the
previously checked path through the north arm. The complete lattice at
1.875 Å retains four isolated lanes at one diameter, including exact
tangency on the caps. At two diameters the selected piece reaches 16
lateral openings.

## Distinguish physical roles within an opening

The named ends use the original hull facets and their patches. The tube's
end bands contain the complete oblique supporting facets with all atoms
beyond `|z|=0.75 nm`, on the chosen end. The cubic and rectangular lattices
and the crossing use the two original faces perpendicular to the route
axis. Checked routes connect the two sides inside the finite parent.
The groove uses an explicitly nonterminal surface measurement.

Near the positive x end of the complete lattice at 0.625 Å, the terminal
and lateral witnesses all belong to original opening `1`. This opening
also serves the opposite end of the route. The edge witness at
`(0.50, 0.50, 0.25) nm` has two verified roles, `terminal_b` and `lateral`,
and is ambiguous by itself. Other witnesses in the same window establish
each role separately. At 1.875 Å the separate near-end control demonstrates
terminal-only access. Its lateral faces are covered and its end facet is
reachable. The adapter used for this study preserves every original
opening identity, witness roles and virtual cap contacts.

## Replay

```bash
python -m devtools.benchlab.route_window_policy "$scratch/policy-python.json.gz" --backend python
python -m devtools.benchlab.route_window_policy "$scratch/policy-rust.json.gz" --backend rust
cmp "$scratch/policy-python.json.gz" "$scratch/policy-rust.json.gz"
```

The study uses bounded developer queries. Later route localization can reuse
this policy for orienting windows and separating end-only reach from lateral
reach. Selections that divide original facets require their own
qualification. Automatic placement of stations and interpretation over an
entire route remain separate from this comparison of declared stations.

Both backends produced the same
[window archive](../../docs/content/benchlab/synthetic/artifacts/local_exits_v1/route_window_policy_v1.json.gz),
SHA-256 `d57dd7629c4d566a60843ade7ddd25b90afd946a29d6c86fafd3d1d5840ff0aa`.
The replays select their backend for strict detection and support location.
They share the same bounded slab reader. The analytical coverage and
clearance tests supply the independent physical checks.
The six profiles include 20 comparison and crossing windows, one
terminal-only control and an explicit mixed edge witness. On Ixtlilton the
complete sequential replays, including capture and the independent tests,
took 10.79 s and 314,076 KiB peak RSS in Python and 8.80 s and 308,360 KiB
in Rust. We used `MolI_dev@3.14`, one worker and one numerical thread. The
isolated Rust clipping binary had SHA-256
`bc717d545e558db12871b1eca635244e1b0181bf74bb01e8dbe29092b1746980`.
Original wet and dry identities, hull opening ownership and the public
registry agree before and after each profile. The focused run passed 41
tests. Ruff, targeted mypy and the offline report checks passed.

The warnings-as-errors Sphinx build at
`8f564ba00193fd8a2b9cff7ae971cb2bc38acc1c` passed. The site check validated
549 HTML pages and 240,257 local links with notebook execution disabled.
The built window archive and rectangular model match the versioned
downloads byte for byte.
