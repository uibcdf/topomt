# Archived proposal for chambers in series

The review below was proposed in `ed962f75`. The implemented
[chain registration](../../DFND/registered_axial_chambers.md#registering-the-complete-chain)
supersedes it. Keep the open questions about nonaxial extents in
[the active itinerary](../../topography_implementation_route.md).

### Proposed extension for review

Keep the existing two-child operation and its return contract.
The read-only measurement now covers step 1 and the partition
checks in steps 4 and 5. Steps 2 and 3 concern registry design.
The outstanding acceptance checks concern the new child identities,
their lifecycle and their physical evidence. This proposal applies
only to the certified axial scope.

1. Use all certified interior minima, ordered along the opening chord.
   Cut them jointly at the captured probe. Require a simple chain
   with one connected part per peak, one peak per part and exactly
   one positive-area portal between each pair of consecutive parts.
   Resolve the original terminal openings by their supports. Reject
   extra paths, bypasses, vanished portals and partial assignments.
2. Retain one `part_of` relation per chamber to its channel. Keep
   exterior incidence and internal portals separate. Each terminal
   room owns one exterior incidence and one internal portal. A middle
   room has **zero exterior incidences and two internal portals**.
   Both neighbors must refer to the same physical portal with opposite
   orientations. Keep simultaneous capacity joins and their two
   incidences independent of any ordering chosen for display.
3. The present [PartOf record](../../../topomt/topography/relations.py)
   requires one mouth and one portal. The current
   [clip](../../../topomt/dfnd/feature_axial_chambers.py) uses a single
   oriented half-space. A middle room needs both bounding half-spaces,
   its connected support and its own key. Review a compatible relation
   representation with the maintainer before changing either contract.
4. Check conservation per wet region and for the parent, including
   regions split across cuts. Recompute the wall patches, contactable
   atoms and limiting contacts on each clipped support. Keep the
   artificial section planes out of the atomic wall area. Require
   complete readback by feature ID after rename, snapshot, source
   reordering and unit changes. Admit all children atomically or
   keep the measurement and reason on the parent.
5. Replay the two four-ring controls and a further held-out chain,
   the original two-room capture and the
   [four competing cuts](../../../docs/content/benchlab/synthetic/chamber_with_four_windows/staggered_window.md).
   Keep broader admission pending separate evidence for curved and
   branching passages. Directional area changes alone cannot select
   a unique boundary for those cases.

**Decision to review for #38.** Prefer a single directed containment
per child with an optional original exterior incidence and an ordered
collection of one or two oriented portal references. Each shared portal
needs one captured geometric identity and two opposite sides. Build
the child support from the parent, the bounding oriented half-spaces
and the unique connected slab. Preserve the original single half-space
key and the existing single-portal accessors on a two-room capture.
Use the new control to reject both artificial mouth IDs and duplicate
containment records for an interior room. Do not persist a local part
number as a cross-capture identifier. Decide how to expose the richer
record before changing the singular fields or admitting more children.
