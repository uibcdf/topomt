# Identify a feature and follow its relations

Each registered topographic feature has a `feature_id` in its own `Topography`. Use `topography[feature_id]` to recover that object, `children_of(feature_id)` to find its related children and `parents_of(feature_id)` to navigate back. The [tube example](reading_topography.md) follows both mouths of one channel.

| Identifier | Question it answers |
| --- | --- |
| `feature_id` | Which entry am I inspecting in this result? |
| `source`, `source_id` | Which method and which source occurrence produced the finding? |
| `atom_indices` | Which atoms in the analyzed input have the stated role for this feature? |

For a supported boundary or point relation, `connect_features(child, parent)` connects two features in the registry. The public lookup and relations use feature IDs. Distinct results may both contain a feature called `CHA-1`. Establish correspondence across probes, structures or frames through the inputs and geometric evidence.

See [results and provenance](../dfnd/results_and_provenance.md) for a native source trace and [the saved CASTp example](interpreting_results.md) for a provider record.
