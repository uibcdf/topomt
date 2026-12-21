# Connected paths in a transverse section or slab

21 December 2026 · Base `ae801710` · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180)

Use the captured strict probe, atom-center hull and registered wet parent.
Find the connected piece containing a free interior station inside either
its plane or a closed slab between two parallel planes. For a slab, two
supplied positions define the cap planes by projection on the normal.
Record the original hull crossings separately from contacts with those
virtual caps. The answer applies to the selected piece and spatial
window at the stated probe. Preserve the ordinary DFND graph and catalogue.

Freeze this panel before comparing the results.

| Support | Independent control and expected outcome |
| --- | --- |
| Four-arm crossing, plane normal X at `x=0.032 nm` | No straight path reaches either side arm from `(0.032,0,0)`. The [two-leg path](route_escape.md#two-different-reasons-for-missing-an-exit) reaches each side arm in this plane. Match the exact native opening IDs by their physical witnesses. |
| Four-arm crossing, plane at `x=0.040 nm` | The entire side-arm section closes across the wall. A slab restricted to `[0.039,0.050] nm` should still prevent hull access from the station. Widen to `[0.030,0.050] nm`. A clear shift to the `0.032 nm` plane followed by the earlier turn must recover both side arms. Check the clipped hull independently. |
| [27-sphere lattice](../../docs/content/benchlab/synthetic/simple_cubic_lattice/index.md), radius `3/16 nm` | The four lanes through `x=0` share a 3D parent. In slabs of half-width `5/32, 6/32, 7/32 nm`, their checked membership has `4, 4, 1` pieces. Tangency at the middle width cannot join the lanes. Neither virtual cap is an opening of the original hull. |
| Dense tube and groove, radius `0.14 nm` | At the middle registered station the tube has no path to the hull in its transverse plane, while the groove reaches its original upper opening. Reuse the independent continuous wall and upward strip certificates. |

Compare both strict capture and point-location backends. For every clipped
piece, retain its original wet owner. Compare the recovered opening sets
with the independent section or slab pieces, matching original hull points
to their two sets of IDs. The reference's new slab-cap patches cannot supply
an original opening. Use exact tangency and a sign reversal of the normal
as controls. Record compute time separately from graph capture and
independent verification. Leave continuity beyond the supplied windows
and automatic choice of slab limits for later work.
