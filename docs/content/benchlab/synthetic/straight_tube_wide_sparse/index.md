# Straight tube: wide, sparse sampling

The later {ref}`exact-model comparison <exact-model-native-carrier-comparisons-2026-11-15-utc>`
fully excludes the submitted native carrier at 5 Å on separately checked
actual-vdW inputs. Its stored center is outside the exact hull; full carrier
exclusion follows independently from source-vertex containment and the complete
hull proof. Earlier observations and native #181/#184 questions remain scoped.

Can a wall made from separate atomic balls enclose a clear passage without
leaking through its sides? This wider companion to the narrow tube lets us
separate a successful channel observation from incomplete physical-boundary
receiving and the limits of local candidates.

The [joint six-case review](../six_case_review.md#a-concrete-explanation-of-the-tube-candidates)
adds a source-bound diagnosis of the 5 Å candidate: nonlocal atom 24 blocks its
stored residence center. Its local value recomputes correctly; complete-hull
exclusion still comes from the independent cover, and #181 remains open.

**Start with [the system](system.ipynb)**, then read [DFND observations](dfnd.ipynb).
The notebooks run independently in fresh kernels. The website keeps long code
inputs expandable, with explanations, tables and figures visible by default.

```{figure} artifacts/straight_tube_wide_sparse_v1/system_study.png
:alt: The 77 atomic centers around a verified axial route, and all-atom clearance along that axis compared with three probe radii.
:width: 100%

The fixed input and its independent passage reference. Markers denote atomic
centers; the continuous reference checks complete segments, not plotted samples.
```

```{toctree}
:maxdepth: 1

system
dfnd
Evidence and replay <artifacts/straight_tube_wide_sparse_v1/README>
```

## Three controls on one fixed input

The model has **77 argon balls**, each of radius 1.88 Å, on seven perturbed
rings. The nominal ring radius is 6 Å, the length is 20 Å and the nominal sampling
parameter is 3.5 Å. Full-precision coordinates define the geometry; the rounded
PDB supplies topology. The carrier is the atomic-center convex hull, with
isolated, nonperiodic exterior conditions.

| Probe | Independent reference | Actual native/public observation | Interpretation and owner |
| --- | --- | --- | --- |
| 1.4 Å | Clear axial route, one complete free region and exactly two free end patches. | Six wet components, seven native links, six other public objects and seven Mouth children. The native physical boundary count is two; the Channel's two contacts resolve. | Selected native interior skeleton is clear. Ten associations for other local candidates remain unknown; wider paths #76 and support diagnosis #181. |
| 2.5 Å | Same clear route, one complete free region and exactly two end patches. | Nine wet components, ten links, eight other public objects and eight Mouth children. Native physical boundary count is unknown: critical-section ordering lies within the numerical margin. | Selected native interior skeleton is clear; boundary availability remains [#184](https://github.com/uibcdf/topomt/issues/184). |
| 5 Å | Every point in the finite hull is covered by expanded balls. | One wet component and an OpenConcavity/Mouth pair; physical arrangement budget exhausted. | Budget [#180](https://github.com/uibcdf/topomt/issues/180); local versus all-atom/public qualification [#181](https://github.com/uibcdf/topomt/issues/181), `needs_review`. |

These are the observed profiles, rather than a claim of complete qualification.
Original executions and the clean-source reader retain separate source/version
identities in the [evidence guide](artifacts/straight_tube_wide_sparse_v1/README.md).
Native links, Mouth children and physical hull patches count different objects.
An unknown count is never interpreted as zero. Additional local candidates do
not establish side-wall openings or additional physical three-dimensional regions.

The [comparison on the exact received DFND inputs](../tube_reference_comparison.md)
checks the six tube profiles together. It shows which local groups have an
independently checked witness and which require more evidence.

## What is independently established

The entire axis has minimum all-atom clearance **3.906596981 Å**, including all
segments and both outward infinite tails. Complete hull certificates prove
68 lateral triangles covered and resolve the 18 end triangles: exactly two
strict-free end patches at both smaller probes. At 5 Å, a sufficient whole-hull
distance bound of **6.594243009 Å** is below the expanded radius **6.88 Å**.
The finite carrier is empty of strict-free centers; unbounded exterior persists.

The two selected native interior skeletons have minimum all-atom clearance
**3.607542780 Å**. Both are clear for their respective probes, while their
original native collision-validation flag remains false. Their segment checks
and the independently certified end-to-infinity axis have different scopes.
The 1.4 Å Channel also retains checked physical attachment paths and exterior
rays; the other local candidates do not acquire that qualification automatically.

### Later complete physical reference

The independent exact validator now receives all three unchanged original
Models: **1/1/0 complete free regions and 2/2/0 free hull patches** at
1.4/2.5/5 Å. Each positive profile has a separately checked 26-point path
between exact hull-end anchors. The free boundary faces and their grouping
match the earlier source-atom-ID references: three free faces per end at
1.4 Å and two at 2.5 Å, with no free wall faces. The 5 Å proof gives exact
zero total probe-center volume in the finite hull.

See the [reference-validator report](../reference_validator_report.md) for
source/Model/proof identities, separate initialization and saved/reprobe costs,
and resource bounds. This strengthens the physical reference while leaving
native #184 numerical availability and #181 public qualification open. The
notebooks, original native observations and downloads retain their source
scopes and bytes; nonempty region-volume precision remains pending.

## Compare the two tubes

| Property | Narrow, dense sampling | Wide, sparse sampling |
| --- | --- | --- |
| Frozen input | [81 balls](../straight_tube_narrow_dense/index.md), nominal radius 3.5 Å, nominal sampling 2.5 Å | 77 balls, nominal radius 6 Å, nominal sampling 3.5 Å |
| Shared 1.4 Å probe | Axis blocked; one complete free region and a bent path are certified. Native skeleton collides; native boundary count unknown. | One complete free region and clear axis; native interior skeleton clear. Two physical patches and Channel contacts resolved; other associations unknown. |
| Shared 2.5 Å probe | Whole finite hull covered; local/public candidates survive. | One complete free region, clear axis and two independent end patches. Native skeleton clear, native boundary count numerically unresolved. |
| Larger exclusion control | 2.5 Å, cover margin 0.296420368 Å | 5 Å, cover margin 0.285756991 Å |

This pair exposes different physical regimes at the same probe sizes. **Both
radius and sampling change**, so it cannot isolate a sampling-density effect.
A nominally sparse wall can still be completely covered by expanded atomic
balls. Neither input is an ideal smooth cylinder. Later independent receiving
now establishes all free-region counts for the six selected tube profiles;
certified nonempty region volumes, aperture area and optimal paths remain open.

## Download and reproduce

Download the {download}`complete wide-tube study <../../../../_static/benchlab/straight_tube_wide_sparse_v1.zip>`,
extract it and follow `README_STUDY.md`. It includes both notebooks, full input,
independent reference helpers, original observations, attribution, environment
inputs and a per-file SHA-256 manifest. Run All uses the specified TopoMT source
revision, writes no retained evidence and makes no original-provider/server call.
Source/environment acquisition can need network access. This is source-bound
receiving, rather than installed-release or platform-matrix qualification.

The existing input was known during development. This is a retrospective,
case-guided study, not a blind benchmark. No original third-party comparison has
been executed for either tube; a later comparison needs eligible matched inputs
and explicit path, carrier, radius and exterior definitions. No general
superiority or biological-accuracy claim follows.

## Development follow-up

The [finding register](https://github.com/uibcdf/topomt/discussions/154) maintains
current version-scoped conclusions. The establishment of this unit is #183;
scientific questions remain with #180, #181, #184 and the wider path work #76.
The earlier narrow-tube findings remain open. Future corrections must add a
linked current interpretation while preserving these original observations.
