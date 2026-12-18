# Straight tube: narrow, dense sampling

With `connectivity_policy='shared_faces'`, the 1.2 and 1.4 Å probes each
give one Channel with two end Mouths. The 2.5 Å probe gives an empty
Topography. At 1.4 Å the certified passage bends around the blocked axis.
The notebook retains the original local-capacity results for comparison.
{ref}`Strict results for both tubes <tube-shared-faces>`

In the middle of this tube a fitting probe can reach both ends. Can it
leave through the side? The [local-exit study](../local_exits_and_walls.md)
checks the whole central hull boundary and measures how far a probe can
move in twelve transverse directions before hitting an atom.

The [dry components and escape study](../surface_groove/passage_banks.md)
places a second barrier inside the hull. At 1.4 Å the probe can
detour around six blocked straight segments while remaining laterally
confined. [Inspect the paths](../surface_groove/inspect_passage.ipynb).

At 1.4 Å the body can protrude across 46 of 76 wet–dry polygons
from the neighboring wet region. At 1.2 Å it can do so across 41
of 83. These [local reach tests](../../../dfnd/measurements.md#when-the-body-crosses-a-blocked-face)
use the molecular reader's radii. None of those placements gives
the center a side exit.

The [whole channel](../../../dfnd/measurements.md#reach-from-other-tetrahedra)
adds six polygons at each radius, bringing the totals to **52 of 76**
at 1.4 Å and **47 of 83** at 1.2 Å. On every polygon reached locally
(46 and 41 respectively), a placement in another tetrahedron covers
part of the same patch. Adding both contributions would count that
area twice.

Across [all incident shores](../../../dfnd/measurements.md#coverage-across-the-shores-of-one-feature),
the area reachable only from other tetrahedra includes contributions
on polygons already reached locally.

| Probe | All incident shores | Covered area | Missed by local placements |
| --- | ---: | ---: | ---: |
| 1.4 Å | 556.97 Å² | 119.16–133.14 Å² | 3.89–14.99 Å² |
| 1.2 Å | 552.71 Å² | 82.24–94.04 Å² | 5.42–14.34 Å² |

Use `get_feature_shore_coverage(feature_id, refine_depth=17)`.
At 1.2 Å the first pass at depth 12 leaves three polygons with
undecided coverage and one more with undecided overlap. Refining
just those four resolves the reach decisions. The intervals above
retain the remaining area uncertainty at source depth 0.

For example, at 1.4 Å the [coverage calculation](../../../dfnd/measurements.md#covered-area-on-one-shore)
on the triangle defined by atoms 1, 6 and 8 (zero-based input order)
gives **2.19–2.48 Å²** out of 9.97 Å². At triangle depth 12 and
source depth 0 the union and overlap have the same bounds. Finer
measurements could still distinguish them.

The [dry cell](../../../dfnd/measurements.md#swept-volume-in-one-dry-cell)
defined by atoms 0, 1, 6 and 8 has a volume of about 0.321 Å³.
The 1.4 Å probe sweeps **0.04856–0.04935 Å³** inside it at target
depth 12 and source depth 2. Both groups can reach at least
0.04773 Å³ of that volume.

Over **402 dry cells**, the 1.4 Å probe reaches 56 from the channel,
including 15 without a shared shore. Another 17 have a shore but
receive zero. The [past-beach volume](../../../dfnd/measurements.md#past-beach-volume-of-one-feature)
is **39.84–43.57 Å³**, including 5.42–6.20 Å³ in cells without
a shore. The center remains in the channel.

The [comparison with two depressions](../surface_groove/opening_shape.md)
measures the volume, curved wall and area of each terminal mouth.
The [notebook](../surface_groove/inspect_shape.ipynb) plots the openings
along the tube at 1.4 Å.

The {ref}`local-capacity comparison <exact-model-native-carrier-comparisons-2026-11-15-utc>`
fully excludes the three submitted native carrier unions at 2.5 Å on separately
checked actual-vdW inputs. Canonical nm receiving, radius-bit differences and
exact domain checks are explicit; earlier case observations remain unchanged.
The physical public-reporting decision stays under #181.

Can a probe travel through a tube even after its straight axis becomes blocked?
This many-cell atomic system tests continuous passage, two physical end openings
and the interpretation of graph-derived channels and paths.

The [joint six-case review](../six_case_review.md#a-concrete-explanation-of-the-tube-candidates)
adds a source-bound diagnosis: all 30 resident centers at 2.5 Å are blocked by
nonlocal atoms although their stored four-atom clearances recompute correctly.
This explains those centers; public physical qualification remains #181.

**Read [the system](system.ipynb) first**, then [DFND observations](dfnd.ipynb).
Both notebooks run independently in fresh kernels from this directory. They
replay independent references and run actual public receiving without original
providers, server submissions or changes to retained evidence.
On the web, expand a code block when you want its implementation; the default
reading route keeps the explanations, tables and figures together.

```{figure} artifacts/straight_tube_narrow_dense_v1/system_study.png
:alt: Atomic tube centers and a verified bent path, with separately labeled lateral displacement along z.
:width: 100%

The finite atomic input and an independently checked bent route. Marker sizes
show atomic centers, rather than the physical ball radii; all axes are Å.
```

```{toctree}
:maxdepth: 1

system
dfnd
Evidence and replay <artifacts/straight_tube_narrow_dense_v1/README>
```

## The three controls

The input contains 81 argon balls (radius 1.88 Å) on nine perturbed rings.
Full-precision coordinates and explicit units define the atomic model; the
rounded PDB supplies topology only. The finite carrier is the atomic-center
convex hull, with isolated, nonperiodic exterior conditions.

| Probe | Independent reference | Initial native/public observation at `b07a20e` | Disposition |
| --- | --- | --- | --- |
| 1.2 Å | Clear axis, independently verified end-to-end path and exactly two free hull patches. | Two wet components; OpenConcavity/Mouth and Channel/two Mouth children; three native links. | Selected skeleton segments are clear; physical patch receiving remains unresolved, [#180](https://github.com/uibcdf/topomt/issues/180). |
| 1.4 Å | Axis blocked, but a bent route remains clear; exactly two free hull patches. | Same public families; physical arrangement budget exhausted. | Selected skeleton collides despite the valid independent route; general physical paths [#76](https://github.com/uibcdf/topomt/issues/76). |
| 2.5 Å | No strict-free probe center anywhere in the finite hull. | Three wet graph components; OpenConcavity/Mouth and Groove/Mouth. | Local candidate/all-atom interpretation needs diagnosis and a public qualification decision, [#181](https://github.com/uibcdf/topomt/issues/181). |

Native links, public Mouth children and physical hull patches count different
objects. The extra local finding does not establish a side-wall opening.
An unresolved physical count is unknown, rather than zero. The large-probe
discrepancy is not yet a diagnosed capacity-solver error: current local operators
use three/four obstacle atoms and do not certify the all-atom free set.

The [comparison on the exact received DFND inputs](../tube_reference_comparison.md)
checks the six tube profiles together. It records the exact hull membership
of the selected centerlines separately from their clearance against the atoms.

## What the references establish

The independently checked bent polyline has minimum all-atom clearance
**1.440735021 Å**, including every complete segment and both outward infinite
tails. Its 1.4 Å margin is **0.040735021 Å**. This establishes one route, without
claiming a globally optimal bottleneck. Separate complete hull certificates
prove that the lateral wall is covered and that the two strict-free patches
are at opposite ends for both smaller probes.

At 2.5 Å, a conservative nominal-grid perturbation bound covers every point
of the finite hull: the actual-atom distance bound is **4.083579632 Å**, below
the expanded radius **4.38 Å**. The unbounded exterior still exists. This is
not an ideal-cylinder volume approximation or a negative conclusion from a
failed path search.

The catalog input was already known during development. These are retrospective,
case-guided references, not a held-out evaluation panel. Original reference
attempts and their explicitly refined protocols are retained alongside the
accepted certificates.

### Later complete physical reference

The independent exact validator now enumerates every free region for these
same three original probe Models: **1/1/0 regions and 2/2/0 free hull patches**
at 1.2/1.4/2.5 Å. The two positive profiles have checked continuous interior-
anchor paths; the 1.4 Å origin is blocked despite the connected free region.
The 2.5 Å proof supplies exact zero probe-center volume in the finite hull.
See the [reference-validator report](../reference_validator_report.md) for
source-bound certificates, original-input identities and separate execution
costs. Certified nonempty region volumes and native/public qualification remain
open. The native observations record their original source and scope.

## Current development boundary

This is a useful diagnostic unit, **not a completed tube qualification**. Its physical boundary and all-atom/public questions remain under #180/#181.
The maintainer has selected the [wide/sparse companion](../straight_tube_wide_sparse/index.md)
to compare matched probe sizes while preserving those unresolved targets. The [finding register](https://github.com/uibcdf/topomt/discussions/154)
maintains version-scoped conclusions; the case's original observations remain
historical evidence when later fixes arrive.

No original third-party comparison has been executed here. A subsequent
comparison needs matching atom/radius models, starting conditions, finite-carrier
versus exterior definitions and an original-execution protocol. Existing
CAVER/MOLE four-atom investigations remain #155/#156. No superiority, general
biological accuracy, optimal path, aperture area or volume-precision claim
follows from this stage.

## Run the study

Open [system.ipynb](system.ipynb) or [dfnd.ipynb](dfnd.ipynb) from this case
directory in a fresh Python 3.14 kernel in the
[TopoMT development environment](../index.md#run-a-case).

The [evidence guide](artifacts/straight_tube_narrow_dense_v1/README.md) explains the order of
protocol commits, retained failed attempts and resource bounds.

## Input identity

The current study and catalog identifier is `straight_tube_narrow_dense`.
The captured input, certificates and original native results keep their
original bytes and source identities; `identity.json` links the present name to
the frozen model hash. The wider, sparsely sampled catalog input is
[`straight_tube_wide_sparse`](../straight_tube_wide_sparse/index.md) (ring radius 6 Å,
nominal spacing 3.5 Å). Its separate unit now has independent references and
actual native/public observations under #183.
