# Measure the whole-region limit at the south offset

Apply the [whole-region calculation](whole_region_limit_protocol.md) to
the [registered south offset](geometric_votes_protocol.md) at 0.9375 Å.
Use the existing independent hull and central-box certificates under
the frozen graph and model identities. The target is the free volume
inside the registered central box. Use the four-mouth component for
the candidate region selections and keep the entire hull for volume
accounting.

Bound every region's volume on both sides. Whole single-region
tetrahedra can be clipped against the box. Resolve split carriers only
where independent regional volume evidence supports the allocation.
If regional volumes cannot be allocated exactly, retain justified
intervals or mark the carrier unresolved and withhold the corresponding
claims. Reconcile the sum of volumes with the stored certificates.

Exclusion costs the volume inside the box. Inclusion costs the volume
outside it. Sum the smaller cost in each region to bound the optimum
over whole-region selections. Test whether a minimizing selection is
connected through the finite DFN. If the minimum is disconnected or
the choices are unresolved, report the unconstrained lower bound
separately from the error of any connected candidate measured.

Compare against the frozen inclusive relative-profile selection.
Record additions and removals with region IDs, source atoms, hop
assignment and inside and outside volume. Report the contributions
from wholly interior omitted regions separately from partial
regions at the boundary. Use the resulting evidence to decide whether
a better regional assignment or a finer spatial description is worth
testing next. The reference box supplies the scoring target and has
no role in producing a DFND prediction. The chamber decision remains
under [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179).
