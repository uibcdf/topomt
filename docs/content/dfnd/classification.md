# From observations to topographic names

Classification interprets a component after its support and observations exist.
The public name is useful, but it cannot supply geometric evidence that was
never calculated.

In a shared-face query, exterior links count connected openings on the finite
hull, and a feature retains the local probe regions that formed it. Its catalog
label has `scope='topological_family'`. Finer morphology and dry-coast
descriptors from the local-capacity query require separate measurements on
these potentially split carriers. The dry records describe adjacency among
carriers without free centers. Selecting [positive-area adjacency](dry_topography.md#when-the-diagonals-differ)
changes the dry grouping and contact evidence. The catalogue still uses
the native wall count below. {ref}`Shared-face construction <shared-face-dfn>`.

## The native signature

The basic observations are the number of native exterior links $L$, the presence
of at least one resident node, and the number of native nonpermeable boundary
wall faces $W$. Current topological naming applies this rule first:

$$\text{has residence and }W=0\quad\Longrightarrow\quad\texttt{percolating}.$$

Otherwise it uses the access/residence table:

| Native exterior links | Resident content | Topological family |
| --- | --- | --- |
| 0 | Present | `void` |
| 1 | Present | `pocket` |
| 2 or more | Present | `channel` |
| 0 | Absent | `degenerate_subprobe` diagnostic |
| 1 | Absent | `surface_concavity` diagnostic |
| 2 or more | Absent | `nonresident_passage` diagnostic |

The classifier remains total over those inputs. A diagnostic branch in code
is not proof that a physically meaningful system realizes it, or that it has
been promoted as a biological feature family.

Zero wall faces means no carrier face counted as a nonpermeable boundary wall.
It does not mean that every boundary point is collision-free. This is why the
tetrahedron's current Percolating label retains its discrete meaning. The
separate `boundary['physical_openings']` observation does not replace the
native signature or the compatibility Mouth promotion policy.

The [paired cubic lattices](../benchlab/synthetic/pathological_jittered_cube/index.md)
show how that rule affects interpretation. At 0.4 Å both lattices have one
free region with 49 matched openings. Displacing the atoms changes the native
wall-face count from zero to 19. The public family changes from `Percolating`
to `Channel`, with zero and 49 promoted `Mouth` children, respectively.
In each lattice a single opening accounts for over 97% of the free
hull area. Both have substantial [curved wall area](../benchlab/synthetic/pathological_jittered_cube/lattice_exposure.md)
where a probe touches an expanded atom.

What can a probe actually do in the middle of these regions? At seven
corresponding positions in each lattice it can leave directly upwards.
In the narrow tube a probe can reach both ends, yet an atom-covered lateral
boundary rules out local escape over the central stretch. The
[BenchLab comparison](../benchlab/synthetic/local_exits_and_walls.md) shows
how these spatial measurements help interpret a topological family.

## Passage and confinement

**Finite percolation** asks whether the probe can cross between two
specified parts $A,B$ of the original hull at radius $r$. Choose the
sides before inspecting the label. In a strict `shared_faces` result let
$I_r(A)$ be the set of finite wet components incident on the free part
of $A$. Then the condition for passage is

$$I_r(A)\cap I_r(B)\ne\varnothing.$$

This uses the interior connectivity before adding `OCEAN`. Exterior
travel would join independent exits as in the
[separated gates](../benchlab/synthetic/separated_gates/index.md).
The two parts can belong to **one** physical opening. For a negative
answer, account for all free contacts on both sides, including ones
omitted by a reporting filter. Only the chosen finite body and probe
are tested. A periodic spanning cluster requires a different model.

Use [`topography.get_boundary_passage`](../user/reading_topography.md#can-the-probe-cross-the-tube-without-going-outside)
to test this intersection on a captured strict result. The two sides
must select disjoint free hull patches. A face can contain more than
one patch. Select by source atom indices for whole triangles or by
patch ID to separate them. The method never cuts a patch in two.

`sides` lists patch, opening and component IDs in input order.
`components` describes all components touching either selection,
including those hidden by `min_size`. Only the IDs in `component_ids`
reach both sides. Within each record, `shared_opening_ids` touch
both selections, `other_opening_ids` touch neither, and
`other_patch_ids` are the unselected free patches. Some of those
patches can still be part of an opening touching an end. Calling the
remaining boundary lateral requires a geometric definition of the ends.

**Bypasses between fixed points.** Use
[`topography.get_point_passage`](../user/reading_topography.md#can-the-probe-go-around-a-blockage)
to locate both positions in the original strict result. A point on a
shared face can belong to several regions. Start from all incident
regions and stop at any region of the target. The route minimizes
crossings within the hull, including inside a void.

To test a detour, remove selected internal transitions. A blocked
patch removes all crossings using it. Where opposite triangulations
overlap, a seam ID selects just one crossing. Keep the endpoint
patches available. After a cut, `from_start` and `from_end` give the
regions and original opening patches reachable from each side.
Each `restoring_crossings` entry would reconnect the points on its
own. Two barriers in series can leave this list empty.

The [side arm](../benchlab/synthetic/channel_with_rejoining_side_arm/index.md#can-the-side-arm-bypass-a-blockage)
illustrates why a cut needs a geometric check. Removing more than a
section can destroy a real detour. Removing too little can leave a
gap within a tetrahedron.

**Lateral confinement** asks where a probe following a given path can
leave it sideways. Specify the transverse plane or slab, the target
boundary and the interval along the path. A verified exit establishes
access there. A failed direction search leaves access unresolved. A
barrier along one path describes that path. Claiming that every
crossing must pass a barrier requires ruling out bypasses.

The [complete cubic lattice](../benchlab/synthetic/simple_cubic_lattice/index.md)
has 24 openings at both 1.250 and 1.875 Å. Both probes cross between
opposite faces. Only the larger one encounters a central band of
positive length with closed sides. Both public results read
`Percolating`. The passage and the local restriction are compatible
observations. The catalogue applies the discrete rule above without
computing a route or sampling directions.

## Morphological refinement

For a one-link resident component, the morphology layer compares the largest
resident clearance with the widest native exterior gate:

$$o=\frac{R_{\rm interior}}{R_{\rm mouth}},\qquad
\Delta R=R_{\rm interior}-R_{\rm mouth}.$$

With a defined positive mouth radius, $o>1$ retains Pocket. At $o\le1$ the
generic refined name is OpenConcavity. Current provisional refinements test
buriedness first, then elongation:

| Condition after the open-concavity decision | Refined name |
| --- | --- |
| Topological buriedness at least 10 | Cleft |
| Otherwise, resident-center PCA elongation at least 2.5 | Groove |
| Neither | OpenConcavity |

Buriedness here counts graph steps, not angstroms. Elongation is a ratio derived
from residence-center spread. The thresholds are catalog policies, not universal
geometric or biological laws.

## Reconstruct the morphology record

`component.morphometrics` supplies the observations used above and additional
descriptors. Native lengths in this dictionary are in nm.

| Field | Current construction | Unavailable/edge case |
| --- | --- | --- |
| `interior_radius` | Largest `R_residence` among resident nodes. | With no resident nodes, the diagnostic fallback uses the full component node list; an empty eligible list gives 0. |
| `mouth_radius` | Largest `R_gate_max` among the component's native exterior links. | `None` without links. It is a local gate summary, not a measured free-aperture radius. |
| `occlusion`, `occlusion_gap` | Interior/mouth ratio and interior minus mouth, respectively. | Both `None` without a positive mouth radius. |
| `enclosable` | Whether the defined `occlusion_gap` is positive. | `None` when the gap is unavailable; a sealed Void does not receive an infinite ratio. |
| `per_mouth_occlusion` | Interior radius divided by each positive link gate maximum, in link order. | Zero/undefined link radii are omitted, so this list need not have one entry per link. |
| `buriedness` | Maximum stored topological depth over the component's transit nodes. | 0 when no depths exist; sealed components also use the flat zero-depth convention. |
| `elongation`, `elongation_axis` | PCA of the eligible residence-center point cloud, with equal weight per node. | Both `None` for fewer than three points or insufficient second-axis spread. |
| `funnel` | Narrowing with topological depth, described in [internal structure](hierarchy_and_paths.md#access-profiles-and-the-funnel-descriptor). | `None` with fewer than four sampled depth levels. |
| `deepest_chamber` | The deepest provisional chamber candidate and its peak/separation summary. | `None` without chamber candidates. |

For center points $x_j$, let $\bar x$ be their arithmetic mean and
$C=M^{-1}\sum_j(x_j-\bar x)(x_j-\bar x)^T$. If its eigenvalues are
$\lambda_1\le\lambda_2\le\lambda_3$, the implemented elongation is

$$e=\sqrt{\lambda_3}/\sqrt{\lambda_2}.$$

The axis is an eigenvector for $\lambda_3$, with arbitrary sign. The software
returns no elongation when $\sqrt{\lambda_2}\le10^{-9}$ in normalized nm, including
a collinear cloud. A single cell therefore has **no estimated elongation**,
rather than elongation zero or one. This point-cloud descriptor is neither a
volume-weighted inertia ratio nor the aspect ratio of a reconstructed surface.

When `occlusion` is `None`, the classifier keeps the topological family; it does
not force the region into OpenConcavity. Missing elongation skips the Groove
test, while the depth test can still select Cleft when applicable.

Names such as `enclosable` summarize the **current support and contacts**. They
do not certify the future lifetime of one unchanged region during a probe sweep:
its nodes, internal connections and contacts can split or disappear. Re-query
and establish correspondence when testing an actual Pocket-to-Void transition.
Likewise, a wide link can mask narrower internal subregions in the global ratio;
the [capacity hierarchy](hierarchy_and_paths.md) records a different observation.

In [three one-mouth examples](../benchlab/synthetic/blind_well_d6_r6/escape.md)
the strict policy reports `Pocket` at 1.4 Å. Only the opened shell can
trap a larger probe on these fixed models. In the well a single parent
splits into two open regions. In the groove the probe can leave directly
above its midpoint. This distinction requires evidence across radii.

The [stepped floor](../benchlab/synthetic/wet_morphology_controls/parent_shape_observations.md)
illustrates a second distinction. A groove-like stretch and a cleft-like
stretch lie along the same opening. Each description applies to its
measured span. The shared-face result keeps one `Pocket` and one `Mouth`.
Refining a type on the whole region and [registering a separate part](../user/feature_hierarchy_doc.md#can-a-groove-be-a-feature-in-its-own-right)
require different evidence.

These current values describe `classify.py` at the reviewed source. They are
included so the result can be reconstructed, not to recommend calibration on
the three teaching cases. The bridge selects the public class from the refined
name while preserving the native family and supporting observations.

## Confidence, margins and identity

For a topological name, `confidence=1.0` means the rule is determined by the
given discrete signature. It does not certify the signature's physical accuracy.
For the one-link morphology decision, confidence scales with distance from the
occlusion threshold; marginality also examines the relevant refinement bands.
Different thresholds have different units and evidence maturity.

Specifically, the current morphology confidence is $\min(1,|o-1|)$; occlusion is
marginal within 0.1 of 1. In the open branch, proximity within 1 depth step of
the Cleft threshold or 0.3 of the Groove threshold also marks marginality.
For example, $o=1.03$ retains Pocket with confidence 0.03. That number is a
distance-based policy score, not a 3% probability of being a pocket. The score
does not incorporate uncertainty in the underlying capacities or PCA fit.

A source/context/support identity is independent of the catalog name. Two
results sharing a display label such as `WET-1` are not thereby the same region,
and a region receiving a new name does not automatically lose its support
correspondence. See [results and provenance](results_and_provenance.md).

Interface status is an orthogonal descriptor. An interface pocket remains a
pocket under its primary geometric classification. Biological pore, tunnel,
binding-site or functional labels need additional evidence beyond an exterior
link count or a registered Python class.

**Reading check:** what does confidence 1 establish for the tetrahedron's
Percolating label, and what does it leave unproved?

```{dropdown} Check your reasoning
It establishes that the supplied resident/wall-count signature selects that
catalog branch without ambiguity. It does not certify all-atom connectivity,
four physical hull patches, or the accuracy of their areas. Those need their
own definitions and independent evidence.
```
