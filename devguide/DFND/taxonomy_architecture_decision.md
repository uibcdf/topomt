# DFND observations and catalogue decisions

DFND separates **support identity**, **measured observations** and **names assigned by a catalogue**. The [native object model](object_model.md) defines the first layer, [the catalogue](feature_catalog.md) lists current predicates and [the public feature map](../../docs/content/user/feature_hierarchy_doc.md) shows what a reader can inspect.

## 1. Support identity

A component has a source support and a contextual key for one result. Its name may change with the probe without establishing that two observations belong to the same temporal track. Exact cell membership can also change when atoms move. Strict connected regions in one carrier may require face-incidence or frame-local witness information. The [identity contract](component_identity_contract.md) describes support keys, comparisons and trajectory correspondence.

## 2. Scientific observations

Retain geometry source, selection, radii, query policy, connected support, residence, wall count, boundary incidences and measurement definitions. Compute or retain derived values with their provenance. A raw record can carry its derived family for compatibility. Changing a catalogue rule must preserve the observations needed to re-evaluate the name.

## 3. Regional names

A resident region with zero native wall faces takes the neutral `Percolating` override. Otherwise residence and native exterior links distinguish enclosed regions and accessible depressions or passages. The local-capacity morphology can use occlusion, buriedness and elongation to refine single-link findings. `classify_topology` and `classify` implement these two decisions. Their [source](../../topomt/dfnd/classify.py) and the [method chapter](../../docs/content/dfnd/classification.md) specify the metrics, tie rules and limitations. A shape type is a catalogue interpretation. It does not identify the region's geometry, chemical character or biological function on its own.

## 4. Derived observations and relations

Keep typed support, measurement and catalogue identity separately inspectable in the native record. A public feature may expose a provisional chamber or throat descriptor on its parent. A distinct registry entry requires a promotion rule and suitable geometry. The [dumbbell](../../docs/content/benchlab/synthetic/dumbbell/index.md) exercises that distinction.

## 5. Access, naming and source policy

Inspect the method's exterior links, physical opening records and registered `Mouth` children separately. The [cubic lattices](../../docs/content/dfnd/classification.md) give a reproducible counterexample to inferring the third count from the second. The [current scientific checkpoint](notebook_laboratory_checkpoint.md) records the pending interpretation. The native wall count and a localized molecular interface have different scientific supports.

## 6. Faces and constrictions

### 6.1 Coast, shore and beach

For strict results follow the [three descriptions](strict_contact_contract.md).
The positive-area option records shores. The strict beach is the part
reached by a probe body from a specified incident region. Its area and
the swept volume behind it remain measurement targets.

For local-capacity results, coast characterizes mixed face permeability on a carrier. Shore and beach label nonpermeable and permeable wet–bank face incidences. A constriction in probe space and a solid septum can be near one another. Identifying one does not supply the support of the other.

### 6.2 Past-beach contact

A permeable incidence on a nonresident neighbor can supply local lining and volume descriptors. Their assumptions, units and reach beyond the boundary must be explicit. Consult [dry topography](../../docs/content/dfnd/dry_topography.md), the [metrics contract](metrics_contract.md) and the [native interface analysis](interfaces.md) before interpreting these descriptors as physical geometry.

The [archived decision](../design_archive/dfnd/taxonomy_architecture_decision.md) retains the original reasoning, probes, thresholds, migration stages, and design alternatives. Current runtime extensions follow the [implementation gates](../topography_implementation_route.md).
