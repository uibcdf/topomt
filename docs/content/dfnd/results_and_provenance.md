# Reading a result and recovering its meaning

The [public result guide](../user/interpreting_results.md) uses a saved CASTp pocket and a native shell to illustrate result identity, measurement provenance and empty results.

The public result is a `Topography` registry of findings. Native DFND objects
remain available for deeper inspection without making the mesh or graph part
of every user's routine workflow.

## Two levels of access

```text
Topography
  public features: type, geometry/measurements, relations, source context
  input_context: selected saved input and correspondence
  dfnd
    raw: native records, parameters and explicit unit schema
    mesh: retained geometry, atoms, tetrahedra and faces
    dfn
      query / parameters
      graph: query states and native exterior links
      components: typed wet and dry registry
      boundary_connectivity: bounded physical hull patches and path evidence
```

A finding's **support** identifies the cells/faces and source atoms behind it.
Its carrier cells need not be entirely free of atomic balls.
A native component is a graph support with a spatial representation. A motif
is an internal substructure or descriptor. A promoted feature is a public
scientific finding. Dynamic attributes containing raw motif dictionaries do not
alone establish the complete public subregion/support contract.

`get_features(...)` returns a set of matching features. To select one when the
query is known to have a single match, use `next(iter(matches))`; inspect the
count or iterate all matches when multiple findings are possible.

## Reading a mesh edge

Each record in `topography.dfnd.raw['edges']` identifies one pair of
atom centers. Its `edge_id` starts at one and follows first appearance
in the current mesh. The record gives the two `local_atom_indices`, their
source `atom_indices`, the center-to-center `length` in nm and every
incident tetrahedron in `tetrahedron_ids`. A shared mesh edge alone
does not establish passage for the probe.

Across triangulations, compare the unordered pair of source atoms
after checking the atom mapping. Row order can change. In results
saved before the December 2026 edge correction, the reported pair
and length could belong to a different edge from the incident cells.
Before using such records, reconstruct each ID from the original
tetrahedra and atom map or repeat the analysis on the preserved input.

## Trace one finding

The executable [worked example](worked_tetrahedron.md) creates `topography` for
the 1.4 Å tetrahedron probe. Its sealed result can be inspected as follows:

```python
from topomt import pyunitwizard as puw

matches = topography.get_features(by='type', value='void')
assert len(matches) == 1
feature = next(iter(matches))
component = topography.dfnd.dfn.components[feature.component_id]
assert feature.source_id == component.component_key
assert feature.support_key == component.support_key
center_angstroms = puw.get_value(feature.center, to_unit='angstroms')
```

This is a trace from public interpretation to native occurrence/support. It is
not a requirement that users rely on display labels or private implementation
functions. Follow [the API reference](../../api/users/api_users.rst) for callable
details and [the geometry guide](../user/dfnd_geometry.md) for operational context.
The [many-cell public walkthrough](../benchlab/synthetic/public_topography.md)
continues to a Mouth and its parent/source mapping. The
[shell inspection](network_and_decomposition.md#advanced-inspection-a-many-cell-center)
also recovers a public center from its full transit-cell support; that center
is a carrier centroid, not a guaranteed free placement point.

## Different identities answer different questions

| Identity | Meaning |
| --- | --- |
| `component_id`, e.g. `WET-1` | A local, rank-derived display selector; rank uses node count. |
| `support_key` | Identifies atom-defined carriers in a local-capacity component. A shared-face component with split cells uses its member regions. |
| `component_key` | Contextual result, side and exact support identity. |
| Public `feature_id`, e.g. `POC-1` | Selector in the captured `Topography` registry. A trusted snapshot preserves its association with the feature's support. |
| Feature `source_id` | Link to the promoted native occurrence; parent wet features use their component key. |
| `external_link_support_key` | Identifies the opening support. Compare it together with the parent wet support and the input context. |
| Track/correspondence | Evidence linking occurrences across probes/frames; not inferred from equal display labels. |

In the shared-face graph, `carrier_support_key` identifies the cells even when two regions occupy different parts of the same cell. See the [split-cell example](scale_and_dynamics.md). Support equality excludes the catalog name. It does not imply equal coordinates
across frames or universal atom identity across independently indexed systems.
Keep the full recoverable support and source mapping, not just a digest.

When comparing captures on the same prepared geometry, match a wet feature
by its support and a mouth by its opening support and parent support. Use
each capture's own feature IDs, local mesh indices and contextual keys when
retrieving those findings. A matching display label in two registries by
itself supplies no correspondence. Different subdivisions of the same
physical space require a geometric comparison.

## Snapshot and source mapping

The captured input context retains selected coordinates, radii, atom order,
frame and radius/hydrogen policies. Numeric geometry is protected and shared
across compatible probe queries. Molecular recovery returns an independent
selected MolSys snapshot when topology is available. Array-only inputs do not
invent molecular topology.

Original molecular-system compatibility references can remain live; use the
saved context to recover what was actually analyzed. Local mesh indices and
original molecular atom indices occupy different spaces. The stored map records
the resolved order, which can differ from the order in the request.

For molecular input, DFND keeps atoms in ascending source index order
after applying the hydrogen policy. If you request `[10, 7, 4, 1]` and
all four atoms survive, `context.selection` retains `(10, 7, 4, 1)` and
`context.atom_indices` reads `[1, 4, 7, 10]`. Local row 0 of the mesh
and of the recovered molecule refers to source atom 1. To inspect a
per-atom array in a chosen order, use `context.local_atom_indices`
with that capture's `source_id` and the retained source indices.
The [worked example](worked_tetrahedron.md#follow-a-public-finding-back-to-its-support)
shows the mapping. With explicit coordinate and radius arrays, the
supplied row order already defines the local axis and is preserved.

## Relations and atom roles

Mouths promoted from native links retain their parent component and face support.
Existing parent/child connectors cover their supported dimensional relationships;
they are not a general containment engine for arbitrary chamber features.

An atom can line several regions or banks. Lining, delimiting, probe-accessible
and contacted atom roles differ. A forced one-owner coloring/selection is a
derived view, not canonical exclusive membership.

Mesh neighbors are also not automatically movement neighbors. The current
`dfn.graph.neighbors` helper filters mesh adjacency by residence labels; a
traversable route must respect the actual face `transit_edge` decisions.
Similarly, `permeability_state='permeable'` records post-policy face admission,
but an internal `transit_edge` also needs the other owner's admission and two
finite transit endpoints. Passing
the face test alone need not create an edge in the query graph.

## Attribution and availability

Scientific attribution is available through TopoMT's optional Ackredit
integration; see [scientific attribution](../user/scientific_attribution.md).
Reading a retained result does not re-execute an original provider.

Distinguish a computed empty result, filtered output, unsupported/uncomputed
geometry and execution failure. A physical record with `not_computed` or `unresolved` availability has no
implied count of zero; its global decomposition and component associations
have separate statuses. Full neutral support/provenance adoption remains under
development even though the native context and source traces are already useful.
