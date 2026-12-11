# Measure the error of the best whole-region chamber

At 0.9375 Å compare the frozen straight and displaced windows against
their certified central boxes. Use only the open chamber's unique
four-mouth component for candidate selections. Keep the other physical
components in the hull accounting. The target is the free space inside
the registered box; its boundary position is independent of the graph.

For each strict local region, integrate its free volume inside the
box and outside it. Use the all-atom volume partition only when the
region has sole ownership of its tetrahedron. Withhold the regional
minimum if a selected component has a split carrier whose parts
cannot be assigned independently. Reconcile the total inside volume
with the previous central certificate and the entire wet support with
the previous hull certificate. Admit zero volumes only when the upper
bound is zero.

With a choice of whole regions, excluding region i misses its inside
volume I_i and including it adds its outside volume O_i. The smallest
possible symmetric-difference volume is the sum of min(I_i, O_i).
If interval comparisons certify each choice, record a minimizing
selection. Record ambiguous choices and the bounds on the minimum
when they overlap. Check whether the minimizing selection is connected
on the open DFN. The unconstrained minimum remains a lower bound for
any selection with additional shape constraints.

Report the regions with positive volumes on both sides, their source
tetrahedra and their costs. Compare the minimum with the frozen
relative-profile support on each geometry. This establishes how much
of the measured error a better whole-region rule could remove on
these controls. The optimum uses the physical reference to choose
regions and is a diagnostic of representation. The public chamber
decision remains under [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179).
