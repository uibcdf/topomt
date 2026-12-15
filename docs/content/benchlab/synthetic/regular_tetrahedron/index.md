# Regular tetrahedron

Can a probe fit inside a gap but fail to pass through its faces? Four equal
atomic balls separate residence from access as we change only the probe radius.

The [joint six-case review](../six_case_review.md) adds current source receiving
and keeps physical patches, native links and public feature counts distinct.

Start with [the system notebook](system.ipynb) for the input geometry and
analytic predictions. The [DFND notebook](dfnd.ipynb) compares those predictions
with a native run on the shared PDB. The [public study](public_topography_v2.ipynb)
follows the same input through Topography.

```{figure} artifacts/native_study_v1/system_geometry.png
:alt: Illustration of four equal balls at the vertices of a tetrahedron.
:width: 75%

Illustration from the earlier idealized study. The system notebook draws the
geometry directly from the shared PDB.
```

## Current observations

The [strict depth query](../../../user/reading_topography.md#how-deep-is-a-pocket-and-what-if-there-is-no-exit)
on the idealized input distinguishes the two states with no mouth
children. At 1.2 Å the single region touches four physical openings
and has depth zero. At 1.4 Å the void has no opening and its depth
is undefined. The table below retains the earlier compatibility query.

| Question / probe | Independent expectation | Native / public observation | Current conclusion / owner |
| --- | --- | --- | --- |
| Access, 1.2 Å | Four disconnected hull patches, all reached from the centroid. | One face cluster; `Percolating`, zero `Mouth` children. | Separate physical view resolves four; native/Mouth compatibility retained; [#151](https://github.com/uibcdf/topomt/issues/151). |
| Enclosure, 1.4 Å | Free centroid, completely covered hull. | One `Void`, no exterior link or `Mouth`. | Enclosure qualified; general paths [#76](https://github.com/uibcdf/topomt/issues/76). |
| Exclusion, 1.7 Å | No free center in the finite hull. | No resident wet component or public feature. | Genuine empty resident result; [conditional volume receiving](../volume_measurements.md) uses the smaller-probe finite supports. |

The [public support and robustness continuation](../public_support_and_robustness.md)
recovers resident/connector supports, dry banks, coast relations, depth context
and source identities on the earlier idealized input. Its availability table
separates native proxies, physical certificates and broader public/interface work.

Can a probe fit inside a gap while being too large to pass through its faces?
This unit studies four equal atomic balls at the vertices of a regular
tetrahedron, with edge **5.300472 Å** from the stored PDB coordinates and native
atomic radius **1.70 Å**. Only the probe radius changes across the three native
experiments.

The method section supplies a
[complete input-to-Topography reading](../../../dfnd/worked_tetrahedron.md)
of the idealized 5.3 Å system, with definitions and source-support inspection.

**Volume continuation — 2026-11-10:** [matched independent and public measurements](../volume_measurements.md)
on the earlier idealized input distinguish carrier, bare empty and probe-center
volumes, with conditional intervals, convergence/error states and recoverable
support. The #75 source
correction is `b7b5a60`; it does not make the fast local stencil an exact integral
or qualify every installed release. Earlier frozen notebook values keep their
original date/source. Wider model/support qualification remains #76.

| Stage | What it explains | Current status |
| --- | --- | --- |
| [System and independent expectations](system.ipynb) | MolSysViewer inspection of the shared PDB, analytic clearances and predictions at the three probes. | Run in JupyterLab to rotate the tetrahedron and inspect its centers and radii. |
| [DFND experiments and analysis](dfnd.ipynb) | Primitive errors, the three probes, raw versus reported results, exterior grouping, a probe sweep and volume limits. | Recomputes the analytic reference and DFND on the shared PDB. |
| [Original-method comparisons](comparisons.ipynb) | Atomic-model audit, original results, diagnostics and spatial interpretation. | Reads original results and verifies the PDB they actually received. |

```{toctree}
:maxdepth: 1

Current public study v2 <public_topography_v2>
System and independent expectations <system>
dfnd
comparisons
Public Topography receiving <topography>
Four boundary openings <boundary_connectivity>
Effective atomic models <atomic_models>
Comparison evidence <artifacts/comparisons_v1/README>
```

## The three experiments

| Probe radius | Geometry predicts | Current DFND observation |
| --- | --- | --- |
| 1.2 Å | Room inside and through all four faces. | One native `percolating` component; four admitted faces grouped into one exterior link. |
| 1.4 Å | Room inside, with all faces sealed to this probe. | One `void` component without an exterior link. |
| 1.7 Å | No room for this probe inside the finite cell. | No resident wet component; the tetrahedron itself still exists. |

The shared PDB gives native face and residence clearances of **1.360229 Å**
and **1.545863 Å**. Their different values explain the intermediate sealed regime.

This control supports the declared symmetric clearances and nonmarginal query
regimes. It does not certify solvent-volume precision, general continuous probe
navigation or biological pocket accuracy. An exterior-link cluster is distinct
from a collection of independently identified physical mouths. The new
[boundary-connectivity certificate](boundary_connectivity.md) on the earlier
idealized input establishes four separate hull patches at 1.2 Å,
while the current native result has one face
cluster and the public `Percolating` has no `Mouth` children. This motivated
the separate physical view now delivered under #151;
compatibility grouping and historical results are preserved. Report filtering
also changes what is displayed without changing the raw geometry.

## How much does the choice of atomic radius matter?

Keep the centroid and the four full-precision centers of the
{download}`ideal tetrahedron <artifacts/regular_tetrahedron_v1/input.json>`
fixed. Allow each atomic radius to range independently from 1.68 to 1.72 Å.
For a given probe, enlarging any atom can only remove habitable positions
and paths. A route that survives with all four atoms at 1.72 Å therefore
works for the whole range. If all exits close even at 1.68 Å, check whether
the centroid still accommodates the probe at 1.72 Å.

| Probe radius (Å) | All atoms at 1.68 Å | All atoms at 1.72 Å | What follows for the centroid |
| ---: | --- | --- | --- |
| 1.30 | Open | Open | Escape is possible for every assignment. |
| 1.35 | Open | Enclosed | Both outcomes occur within the allowed range. |
| 1.40 | Enclosed | Enclosed | The probe fits and has no exit throughout the range. |
| 1.54 | Enclosed | Excluded | Escape is impossible throughout. Whether the probe fits depends on the radii. |
| 1.60 | Excluded | Excluded | Every assignment excludes the probe. |

Both strict DFND backends reproduce the independent power-cell reference
at each endpoint. The table concerns this fixed position and finite hull.
The ±0.02 Å band defines the synthetic experiment. A molecular application
would need a physically justified range for its atom types.

## Inputs, results and reproducibility

All four notebooks get the
{download}`shared PDB <../../../../../topomt/data/systems/synthetic/regular_tetrahedron.pdb>`
from `tpm.systems['regular_tetrahedron']['regular_tetrahedron.pdb']`.
Its coordinates have three decimal places in Å. The system and DFND notebooks
derive their analytic references from those coordinates. The public notebook
runs `get_topography(method='dfnd')` and checks geometry and volume on the same
finite hull. The comparison notebook verifies that the original engines
received those PDB bytes and reads the saved results without rerunning them.
Each engine's effective atomic radii and probe definitions remain part of the
comparison.

The earlier [public receiving audit](topography.md),
{download}`independent reference <artifacts/native_study_v1/system_reference.json>`
and {download}`DFND observations <artifacts/native_study_v1/dfnd_observations.json>`
document the idealized model with an edge of 5.3 Å. Its coordinates and radii
are recorded in the {download}`original input.json <artifacts/regular_tetrahedron_v1/input.json>`.

Figures from the earlier native study: {download}`system geometry <artifacts/native_study_v1/system_geometry.png>`,
{download}`independent regimes <artifacts/native_study_v1/system_thresholds.png>`,
{download}`three DFND probes <artifacts/native_study_v1/dfnd_probes.png>` and
{download}`DFND sweep <artifacts/native_study_v1/dfnd_sweep.png>`.

The [comparison stage](comparisons.ipynb) adds a separately frozen protocol and
new pyKVFinder/GHECOM/CAVER/MOLE observations. Atomic radii differ from the native
reference; successful output, invalid files and original failures remain distinct.
An explicitly declared positive-cutoff diagnostic follows pyKVFinder's failed
zero-cutoff controls. Raw inputs, bundles, receipts, two figures and a
{download}`quantity-aware report <artifacts/comparisons_v1/comparison_report.json>`
are retained under `artifacts/comparisons_v1/`. The
[artifact guide](artifacts/comparisons_v1/README.md) explains original execution
and evidence history. This is characterization, without an accuracy ranking.

The [effective-radius follow-up](atomic_models.md) resolves the assignments that
were still unknown at the comparison checkpoint: GHECOM uses 1.87 Å and CAVER
uses 1.70 Å for these four carbon rows. A separate atom-name-alignment control
leaves both assignments unchanged. This changes the independent probe regimes
for GHECOM's atomic-ball model, without revising earlier observed outputs.

See the [current comparator disposition](../comparison_disposition.md) for retained
original results, unmatched observables and issue-owned eligibility work.

## Physical implementation and retained receiving

**Physical source increment — 2026-11-10:** the bounded DFND record now
computes separate hull patches and path-supported contacts. The independent
five-row panel gives tetrahedron 4/0/0 at 1.2/1.4/1.7 Å, closed shell zero at
0.2 Å and opened shell one at 1.4 Å. Native links, public classes and Mouth
promotion are preserved. The [method chapter](../../../dfnd/exterior_and_boundaries.md)
explains recovery and unresolved availability; wider path/geometry qualification
remains [#76](https://github.com/uibcdf/topomt/issues/76). Earlier versioned
reader outputs retain their source/date; they do not establish a present absence
of this capability. The fixing source is `4fc2353`.

Formal source receiving: {download}`protocol <artifacts/physical_refinement_v1/protocol.json>`
and {download}`complete physical observations <artifacts/physical_refinement_v1/observations.json>`.
These records are fixed-unit nm evidence with explicit schema, source context,
clipped support and attribution; they are not a saved Topography interchange API.

The [finite three-case acceptance](../three_case_disposition.md) records what
these controls establish and the explicit boundaries for the next study.
