# How Topography represents a result

`Topography` is a mapping from result-local feature IDs to topographic features. A scientific user can select a type, recover a location and follow parent/child links using the same operations on a native or imported result. Start with the [tube and its mouths](../user/reading_topography.md), then [read a saved CASTp measurement](../user/interpreting_results.md).

## Registry and evidence

`BaseFeature` and its dimensional subclasses implement the common interface. The [feature map](../user/feature_hierarchy_doc.md) lists the registered scientific types and explains catalogue dimension, support and detector availability. The registry owns IDs, indexes and links. A qualifying relation connects registered endpoints. The current parent/child interface supports a 2D parent and a 0D or 1D child. Richer relations between regional features and participant-aware evaluations are development goals.

A supported input snapshot identifies the analyzed atom selection and frame. Features retain their source IDs and available evidence, such as mapped atoms, native geometry, original result files and measurements with units. For an imported result, each measurement retains its provider's definition. Some external engines return their own specialized output through `get_provider_output`. Consult the [provider guide](../user/third_party_engines.md) for the route available to each.

## Native method

The DFND substrate lives under `topography.dfnd`. A connected component has graph membership and a spatial representation. Its motifs can describe internal organization. Only admitted findings enter the public registry. The [method section](../dfnd/index.md) describes the scientific query and its promotion rules. The [API reference](../../api/users/api_users.rst) describes the operations on the resulting map.
