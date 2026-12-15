# DFND components, spatial support and public features

DFND owns the probe-specific network and the evidence for its interpretation. `Topography` owns the public **topographic features** and their relations. The [public feature map](../../docs/content/user/feature_hierarchy_doc.md) defines the vocabulary shared with other methods. The [Topography contract](../topography_conceptual_contract.md) governs public support, identity, provider evidence and future extensions.

## Component and spatial representation

A DFND component is a connected part of a specified network. The graph membership and its spatial representation describe the same object. Its source cells, connected regions, boundary faces or patches, and lining atoms answer different questions about its extent. The union of source atoms alone cannot distinguish disconnected regions in one tetrahedron.

- The `local_capacity` policy builds transit edges from admitted tetrahedra and faces. Wet components are the finite components after removing the exterior root `OCEAN`. A component can contain nonresident connectors.
- The `shared_faces` policy resolves separate free probe-center regions within a cell and their incidences with connected patches on a shared face. Two regions can have the same four carrier atoms. The region graph retains their distinct support. The full-dimensional dry tetrahedra still belong in the dry graph with their face adjacency, source atoms and boundary evidence.
- The dry-side decomposition supports studies of lining, separation and relief. A dry bank by itself identifies neither a surface protrusion nor a molecular participant.

Follow the [network derivation](../../docs/content/dfnd/network_and_decomposition.md) for the precise query predicates. The [identity contract](component_identity_contract.md) distinguishes source support, contextual occurrence and run-local addresses.

## Where the evidence lives

| Question | Entry point on a native result |
| --- | --- |
| What molecular geometry and frame entered this calculation? | `topography.input_context` on routes that captured it. |
| Which cells, atoms and face neighbors form the probe-independent substrate? | `topography.dfnd.mesh`, including `mesh.neighbors(tetrahedron_id)`. |
| What belongs to the probe-specific network? | `topography.dfnd.dfn.graph` and `dfn.components`. Use `graph.region_neighbors(region_id)` for strict region adjacency. |
| Where are dry contacts across different triangulations of one interface? | With [positive-area adjacency](strict_contact_contract.md), inspect `dfn.components.interfaces` for shores and hull contacts and each dry bank's `raw_record['dry_edges']` for neighboring dry cells. |
| Which native record supports this result? | `topography.dfnd.raw`, the component's contextual key and its source indices. |
| What happens at another probe radius? | `topography.dfnd.at_probe(...)` reuses compatible mesh data and returns a new query. |
| Which scientific objects did the catalogue admit? | Iterate over `topography.values()`, query `get_features`, then follow the public parent/child links. |

The native component registry distinguishes wet and dry components, supports family/side selection and keeps adjacency coherent during supported mutations. See its [implementation](../../topomt/dfnd/components.py) and the [mesh and query contract](checkpoint_query_contract_2026_06_14.md).

## From a component or motif to a finding

A component supplies observations. The [native catalogue](feature_catalog.md) interprets them under the query policy. A reporting filter may omit a component. A supported resident component can give a regional feature and, where the family admits them, separate `Mouth` children with their own source evidence. Dry components, unpromoted contacts and provisional motifs remain available for native inspection. Imported features have their provider's own provenance.

A **motif** is a localized native substructure or descriptor on a component. An external opening can supply a supported boundary child. In the [dumbbell](../../docs/content/benchlab/synthetic/dumbbell/index.md), the two chamber motifs and intervening throat at 1.4 Å remain inspectable on the parent, with their native support. They have no independent public feature IDs. A measured clearance, neck width or area is a property. A future nested regional feature would need independently recoverable support and a public relation that admits its endpoints.

Parent and child IDs are local to a `Topography`. A promoted regional DFND feature keeps the component key as its source ID. A promoted mouth carries its own external-link key and the parent component key. Across probes or frames, compare support and correspondence explicitly. See [scale and dynamics](../../docs/content/dfnd/scale_and_dynamics.md).

## Boundaries, lining and exterior access

In the local-capacity representation a wet–dry face incidence identifies a contact with a bank. Shore and beach distinguish nonpermeable and permeable incidences. Lining can involve several banks or overlapping atoms. Component-level contact with a bank and molecular contact with a second participant are different measurements. See the [native interface study](interfaces.md) and [dry-side definitions](../../docs/content/dfnd/dry_topography.md).

An exterior link counts or clusters contacts under its own query. Physical openings are connected free patches on a stated boundary. Their incidence, the reported native family, and the registered children each have a separate interpretation. The [paired cubic lattices](../../docs/content/dfnd/classification.md) give an example with 49 matched openings and different public families. For revision-specific terminology and design phases, consult the [design archive](../design_archive/README.md).
