# Bound lateral access along a complete supplied route

21 December 2026 · Base `d365cfd2` · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180)

Use the existing physical terminal facet assignments and one probe diameter
as the primary window width. Verify every segment of the supplied polyline
against the independent all-atom model inside the atomic-center hull. Use
each straight leg as the slab normal. Report arclength per leg and keep
orientation changes at vertices explicit. The lengths cover the route
and leave isolated turns and endpoints without a pointwise label.

For each nonzero leg parameterized from 0 to 1, let `h` be the probe radius
in units of leg length. Use `ceil(1/h_lower)` equal initial intervals. For
an oblique leg enclose `h` outward on a binary grid of increment `2^-30`
in leg parameters. Use exact `h` when the leg length is rational. The
inner slab for an interval `[a,b]` is `[b-h_lower, a+h_lower]`. It contains
the interval and lies inside every centered slab for stations in it. The
outer slab `[a-h_upper, b+h_upper]` contains every one of those centered
slabs. The intervals operate inside the original hull.

Read the clipped piece on the checked route at the interval midpoint. A
connected lateral witness in the inner slab proves lateral access all
along the interval. Any station can follow the clear route inside the
inner slab to reach that witness. An outer slab with no hull access or
only verified terminal access proves absence of lateral access throughout
the interval. A path from any station in its smaller window would also
lie in the outer piece. Keep terminal-only evidence separate from proving
absence of any hull contact. Reuse the existing mixed-role and unresolved
ownership rules. Preserve original opening IDs and virtual cap contacts.

Bisect an undecided interval at most twice. Keep any remaining interval
unresolved, including positive outer and inconclusive inner outcomes or
a midpoint on the hull. Classify by the tests alone, assigning no label
from adjacent samples. Sum disjoint interval lengths with outward bounds.
Report the physical scale, both controlling slab scopes and the
uncertainty. Candidate intervals at a single station can differ at other
scales, as the earlier window study shows. This study asks about probe-center
confinement at the primary scale and does not infer a topographic family.

## Independent controls

- Bent route through the narrow dense tube. Use the archived free path
  and compare the outer slabs within the earlier continuously covered band
  against exact intersections of their planes and the input hull.
- Surface groove. Use the transect from x = −0.45 to +0.45 nm at y = 0,
  z = 0.55 nm. Verify the upward escape segment in each inner slab.
- Four-arm crossing. Use the original full west–east route. Check the
  independent two-turn path to the north arm wherever that path lies
  inside the slab. A slab near an end can exclude the x-coordinate of
  the turn and then needs its own connected-piece evidence.
- Both probes of the complete cubic lattice and the reserved rectangular
  transfer. Use the original through-lane. For each tested slab, the bound
  on distance to the nearest x row is attained at a clipped slab end or at
  a midpoint of consecutive rows. Together with the fixed quarter-nm
  bound on the transverse coordinates it establishes complete lateral hull
  coverage or provides an exact path to a side. At 1.875 Å in the cubic
  lattice the centered window at x = 0 is tangent on the side faces.
  This isolated negative does not establish a confined interval of
  positive length.

Compare the Python and Rust strict backends on one low-priority CPU with
a bounded runtime. Keep the original wet and dry graphs, opening ownership
and public registry intact in each comparison. Record the actual solver
settings and unresolved lengths. Any unexpected disagreement with the
independent geometry remains a discussion item before any DFND change.
