# How much of a feature does a selection cover?

A pocket can be compared by the volume its probe can occupy, a mouth by
the area of its aperture, and a channel axis by the length of its path.
Choose the physical support that answers the question. A channel's lining
and its interior give different comparisons even when both describe the
same registered feature.

Use `tpm.tools.features.FeatureExtentReference` when the selection and a
reference can be expressed on the same disjoint elements. For each element
supply its measure inside and outside the reference. A selection includes
whole elements. A reference can cross them.

Suppose two aperture patches measure 2 and 2 nm². The first lies wholly
inside the reference opening, and half of the second lies inside it.

```python
from topomt.tools.features import FeatureExtentReference

patch_key = 'example/frame-0/probe-1.4A/aperture-patches'
ref = FeatureExtentReference(
    {10: (2, 0), 11: (1, 1)},
    unit='nm**2', support_key=patch_key, reference_key='reference aperture',
)
score = ref.compare([10], support_key=patch_key)
print(score['captured'], score['coverage'], score['purity'])
# Bounds on 2 nm², 2/3 of the reference area and 1 of the selected area.
```

**Coverage** asks what fraction of the reference the selection includes.
**Purity** asks what fraction of the selection belongs to the reference.
`missed` and `excess` give the two errors in the declared unit.
`symmetric_difference` adds them. `minimum_union_error` is the least
error achievable by any choice of whole elements. Here the partially
covered patch contributes an unavoidable 1 nm². An undefined fraction
has value `None` when its denominator can be zero.

| Available support | Selection passed to `compare` | Measure supplied |
| --- | --- | --- |
| Probe-accessible cell regions of a pocket, chamber or void | Region IDs in this result | Habitable volume, e.g. nm³ |
| Patches of a mouth or a surface feature | Patch IDs on the same surface | Area, e.g. Å² |
| Segments of a channel path or ridge | Segment IDs on the same path representation | Arc length, e.g. nm |
| Matched discrete sites | IDs in a common site set | An integer `count` |

With a registered strict DFND mouth, pass `mouth.patch_ids` when the
partition uses its hull patch IDs. A strict channel supplies
`channel.region_ids` for a comparison on wet regions. A motif or a
proposed group can supply its own selection from the same partition.
Keep the frame, probe, coordinate system and element namespace in the
support key. The caller supplies the common representation, reference
and measures. An atom list supports a count of matched atoms. Comparing
cavity volumes from different engines also requires spatial registration
and a common volume partition.

The returned bounds are pairs of exact Python fractions. Supply an
enclosing pair such as `('1/3', '2/5')` for a measured interval. A scalar
specifies one value in the explicit unit. Uncertainty in those inputs
propagates into the comparison. A scalar from a numerical estimator
retains the precision and assumptions of that estimator.

The [five gate states in BenchLab](../benchlab/synthetic/channel_with_wide_blind_side_arm/index.md#how-far-does-the-arm-extend)
exercise the volume route. Their reference plane defines the question in
that fixture. Other features may require a different reference geometry.

## Which other measurements apply?

| Question | Evidence the analysis needs |
| --- | --- |
| Which groups grow from the deepest locations? | For the public ocean-depth bottom-up tree, an original strict wet component and a reachable exterior mouth. |
| Through which mouth does a walk leave? | A connected transition graph, a jump law and absorbing exits. The public fugitive walks also need a chosen mouth to orient the hops. |
| Where does the injected probe spend its steps? | A specified injection, transition and termination rule. |
| What is the relative configurational free energy? | Equilibrium weights on the selected disjoint regions. |
| How do imposed exit fractions change the paths? | The current maximum-caliber operation needs a completed two-exit sample and target fractions supported by it. |

A closed void can have a measured volume and a configurational profile
while its depth to the ocean is undefined. An aperture can be compared
by area while its parent channel supplies the graph for a first-exit
calculation. [DFN component analysis API](../dfnd/component_analysis.md)
