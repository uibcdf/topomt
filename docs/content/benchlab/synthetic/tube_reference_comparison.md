# DFND and the independent reference on the two tubes

We asked two questions. Does the probe fit through either tube when the
clearance is checked against every atom? What can we infer about the paths
and features that DFND reports on those same inputs?

We ran both DFND connectivity policies for all three probes on each tube.
The rounded PDB supplies topology. DFND receives the stored full-precision
coordinates directly in nanometers. The independent verifier
uses the exact binary values of DFND's received centers, assigned vdW radii
and probe, with the closed convex hull of those centers as its observation
domain. The radii differ at the binary64 level from the supplied-radius
references. Each received model is therefore recorded separately.

The saved cell partitions serve as proposals. Every power inequality is
compared exactly on the two inputs, and the target proof recomputes strict
free vertices, edges, region connectivity and boundary incidence. A fresh
checker also integrates the target volume and checks the original precision
request for the total and every region. Source identity, volume definition
and exact bounds are retained in the comparison artifacts.

(tube-shared-faces)=
## Strict probe-center connectivity

We used `connectivity_policy='shared_faces'` and `min_size=0` to inspect
every component. The query returns one Channel with two Mouth children
whenever the probe can pass, and an empty feature collection when it can no
longer fit anywhere inside the finite hull. At the shared 2.5 Å probe,
the narrow tube is closed and the wide one remains open.

| Tube | Probe radius | Connected free regions | Hull openings | Public Topography |
| --- | --- | ---: | ---: | --- |
| Narrow, 81 argon atoms | 1.2 Å and 1.4 Å | 1 | 2 | 1 Channel, 2 Mouths |
| Narrow | 2.5 Å | 0 | 0 | Empty |
| Wide, 77 argon atoms | 1.4 Å and 2.5 Å | 1 | 2 | 1 Channel, 2 Mouths |
| Wide | 5.0 Å | 0 | 0 | Empty |

The dry graph is available at all six probes. At 1.4 Å, 402 tetrahedra in
the narrow tube and 270 in the wide tube are dry while a channel passes
through the remaining carriers. Once the probe is fully excluded, all 445
tetrahedra of the narrow tube form one dry bank with 867 shared-face edges.
All 347 tetrahedra of the wide tube likewise form one bank, with 651 edges.
These banks retain the atom supports needed to study the wall and its
[surface relief](../../dfnd/dry_topography.md).

At 1.4 Å the narrow tube blocks the straight axis. The independently
checked bent path joins the ends, and the strict graph recovers their
connection. On the wide tube at 2.5 Å the strict query resolves both
openings. The earlier local boundary calculation reported an ambiguous
numerical ordering on that profile.

For each probe we checked the exact atomic input against the archived model
and reverified its independent topology certificate. Across the six profiles
we located all 229 DFND node witnesses and all 14 hull-face patch witnesses
in those certificates, and checked the ownership of the public Mouths. On
the wide tube, six free face patches at 1.4 Å form two openings. At 2.5 Å,
four free patches again form two openings. On the two exclusion controls the
certificates establish that the complete finite hull has no free center.
The strict query supplies connectivity. The independent verifier supplies
the bent reference path and free-volume measurements. Generating a
collision-free DFND centerline remains a separate task.

The six profiles can be replayed locally with
`python -m devtools.benchlab.tube_shared_faces --check-reference`.
[Narrow tube](straight_tube_narrow_dense/index.md) · [Wide tube](straight_tube_wide_sparse/index.md)

### Single-core timing

Both revisions below use `shared_faces` on the original argon models. We
compared the baseline `950fc54` with the optimized revision `2e1f272`. For
each tube and probe, we timed the full `get_topography` call from a prepared molecular
system to the public result. Mesh construction, graph assembly and feature
promotion are included. Loading the fixture, loading the optional Rust
extension and checking the independent certificate happen outside the timer.

Each configuration ran in three fresh processes with the profile order
varied between repetitions. All work ran sequentially on one pinned CPU
with one numerical-library thread, niceness 10 and a 4 GiB process
address-space ceiling. Python clipping is the public route. Rust clipping
is the optional development build. The table gives median wall time in seconds.

| Tube and probe | Python before → after | Rust clipping before → after |
| --- | ---: | ---: |
| Narrow, 1.2 Å | 5.71 → 5.00 | 2.93 → 2.27 |
| Narrow, 1.4 Å | 5.54 → 4.88 | 2.78 → 2.17 |
| Narrow, 2.5 Å | 2.84 → 2.57 | 1.48 → 1.21 |
| Wide, 1.4 Å | 5.30 → 4.52 | 2.93 → 2.19 |
| Wide, 2.5 Å | 4.44 → 3.95 | 2.24 → 1.90 |
| Wide, 5.0 Å | 1.16 → 1.11 | 0.76 → 0.73 |

The improvement at the common 1.4 Å probe was 12.0% and 14.7% with public
Python clipping, and 22.0% and 25.3% with Rust clipping, for the narrow
and wide tubes respectively. The smallest observed change was on the closed
wide tube at 5 Å. All 72 timed queries preserved each profile's complete
graph fingerprint, including rational witnesses and work counters, and the
public feature identities. Individual times, execution order, revisions
and reference results are in the {download}`six-profile record <artifacts/tube_shared_faces_v1.json>`.

## Reading the comparison

- A **region** consists of connected positions where the probe center has
  strict clearance from all atoms. A **hull patch** is a connected opening
  on the specified boundary. A checked path connects the two openings in each
  positive control.
- DFND's **wet groups** and public **Mouth** objects describe the local
  graph and its links. Their counts describe separate observables.
  An unavailable physical count is shown as unknown.
- The **selected centerline** is the sequence of points returned by the
  native graph routine. We check segment clearance and exact hull containment
  separately, and retain the existing native collision-validation flag.
  A clear interior polyline establishes clearance along those segments.
  Its attachment to each end needs its own evidence.
- A free point inside a group's tetrahedra proves that their union
  contains some free space. A complete cover can prove the union empty.
  An unresolved union has neither kind of evidence in this comparison.

The control is the strict free set within the finite center hull. The
calculation does not classify the unbounded exterior.

## Six retained profiles

The following table records the original `local_capacity` query, which
remains the default. Its wet groups, paths and public objects can be
compared with the strict results above on the same received geometry.

The reference returns one connected free region with a checked path between
two hull patches at each of the four smaller probes. It certifies exact
zero free volume for the two largest probes. The four positive volumes
below are rounded for display. The original precision request passes for
the total and each region in all six profiles.

| Tube and probe | Reference regions / hull patches | Reference volume (nm³) | DFND wet groups | DFND physical patch count | Selected DFND centerline clearance |
| --- | ---: | ---: | ---: | --- | --- |
| Narrow, 1.2 Å | 1 / 2 | 0.0153698025 | 2 | Unknown · work budget | All segments clear of atoms |
| Narrow, 1.4 Å | 1 / 2 | 0.0046673315 | 2 | Unknown · work budget | Five segments blocked inside the hull |
| Narrow, 2.5 Å | 0 / 0 | 0 exactly | 3 | Unknown · work budget | No Channel centerline |
| Wide, 1.4 Å | 1 / 2 | 0.5493622459 | 6 | 2 · both Channel contacts resolved | All segments clear of atoms |
| Wide, 2.5 Å | 1 / 2 | 0.1946383914 | 9 | Unknown · numerical ordering | All segments clear of atoms |
| Wide, 5.0 Å | 0 / 0 | 0 exactly | 1 | Unknown · work budget | No Channel centerline |

DFND reports one `Channel` in each of the four positive profiles and none
in the two exclusion controls. An exactly located free resident point
lies in each of those Channel carriers. The independent paths prove that
the physical passages exist. The fifteen other wet groups in the positive
profiles remain unresolved at carrier scope. The comparison retains them
as local observations.

All four selected native centerlines have one vertex outside the exact
hull by less than `3e-16 nm`, measured as the maximum perpendicular excess
over a violated hull plane. The exact containment test records those
vertices without snapping. Three centerlines are clear of every expanded
ball along all their segments. The narrow 1.4 Å centerline has five blocked
segments with endpoints inside the hull. This steric failure is separate
from endpoint roundoff. The validator supplies a separate clear bent path
for the same model and probe.

The narrow 2.5 Å profile still reports `OpenConcavity`, `Groove` and two
`Mouth` objects. The wide 5 Å profile still reports `OpenConcavity` and one
`Mouth`. The full exclusion proof covers every tetrahedron in the four
wet groups of these controls, including the narrow connector-only group.
This makes the physical qualification of the promoted local objects an
explicit review question. The checked volume describes the complete
probe-center free set, so it should be compared with a physical volume
defined on that same set.

## What to inspect in BenchLab

The channel detection and exclusion controls give a reproducible baseline
for manual inspection. For a positive case, inspect the Channel, its
Mouth links, the physical boundary status and the selected centerline
individually. Use the bent reference path for the narrow 1.4 Å control
to see why a channel can exist while the selected centerline collides.
For an exclusion control, inspect which native features still appear
and how clearly the interface communicates their local meaning.

The physical interpretation of the default `local_capacity` features is tracked in
[Forgejo #136](https://git.uibcdf.org/MolI/topomt/issues/136).
[Forgejo #135](https://git.uibcdf.org/MolI/topomt/issues/135) owns physical
boundary work limits, and [Forgejo #139](https://git.uibcdf.org/MolI/topomt/issues/139)
owns the wide-tube numerical boundary ambiguity.

Download the {download}`complete comparison capsule <artifacts/tube_reference_comparison_v1/receiving.zip>`
and the {download}`profile summary <artifacts/tube_reference_comparison_v1/summary.json>`.
The capsule includes the six exact received models and certificates,
public observations with support and relation records, exact point and
path checks, source identities, replay scripts and resource receipts.

```{toctree}
:hidden:

Evidence and reproduction <artifacts/tube_reference_comparison_v1/README>
```
