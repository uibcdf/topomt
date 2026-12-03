---
summary: Measure strict DFND on changing crambin coordinates and verify lineage across a controlled Delaunay flip.
issue: https://git.uibcdf.org/MolI/topomt/issues/168
status: resolved
opened: 2026-12-03
closed: 2026-12-03
severity: medium
verification: measured
area: [dfnd, performance]
guard: tests/test_dfnd_trajectory_frames.py::test_delaunay_flip_changes_carriers_but_preserves_one_verified_track
normative:
blocked_by: []
supersedes: []
---

# Strict DFND on changing frames

## Inputs and reference

The eight frames start from the [pinned 1CRN PDB](../DFND/corrections/protein_pilot.md)
with 327 heavy atoms and a 1.4 Å probe. The first frame preserves its coordinates.
Each subsequent frame shifts atom positions by one further multiple of a
fixed, atom-index-dependent dyadic vector. Its largest component per step is
$2^{-10}$ nm. Atom identities, chemistry, selection and radii stay fixed.
The series has structure IDs 10 through 17. It is a designed perturbation of
one structure. The frame index has no simulated time unit.

Each route calls public `get_topography` for each frame. The full route
resolves the atom selection and radii on every call. The prepared prototype
reuses exactly those two operations and their source-index mapping, retaining
the complete MolSysMT frame conversion, selected snapshot extraction, mesh
geometry, graph construction and public promotion. A temporary developer
context intercepts the two receipt operations. Both routes agreed on every
substrate, raw, public and dry-bank fingerprint and on the recoverable
structure ID and coordinates. Python and the native Rust pilot gave identical
results for those fields. The first frame also matched the earlier pinned
single-frame record.

## Reference control for a Delaunay flip

The three equatorial vertices of the bipyramid lie on a circle of radius 5 Å
and surround the origin. The apices lie at $z=\pm h$. The power of the lower
apex relative to the circumsphere through the equator and the upper apex is
$2(h^2-25)$ in Å². At $h=4.875$ Å, the Delaunay tetrahedra share the axial edge
(three tetrahedra). At $h=5.125$ Å, the tetrahedra share the equatorial triangle
(two tetrahedra). Both frames use the same five argon atoms and probe.

The independent whole-hull reference found one free region and one hull
opening at each sampled height. It checked three and two interior witnesses,
respectively, and six hull-face witnesses at each height. The public DFND
components had different carrier keys and the same five supporting atoms.
The lineage helper used Jaccard overlap 1.0 and retained the same track.
The existing six-atom split/merge test covers a known connectivity change.
Protein tracking requires independent qualification of the overlap threshold.

## Timings and interpretation

Each engine ran both receiving routes in each of two fresh processes. The
order of the routes was reversed between processes. The table pools the
seven changing frames from both repetitions. First-frame times, exact phase
times and all fingerprints are in the [measurement record](../DFND/corrections/changing_frames_2026_12_03.json).
The driver prepares the series in memory before timing. Within a frame,
mesh construction and the residence calculation are nested within geometry.
One numerical-library thread was allowed per process. The Rust run used two
workers with affinity to two cores on the shared host.

| Route | Full p50 | Full p95 | Prepared p50 | Prepared p95 | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: |
| Python, one core | 4.34 s | 4.60 s | 4.01 s | 4.28 s | 433 MiB |
| Rust pilot, two workers | 2.19 s | 2.73 s | 2.23 s | 2.55 s | 465 MiB |

The matched per-run median reduction in molecular receiving was 3.6–5.8 ms
for Python and 1.7–6.4 ms for Rust. Preparing the inventory once took 33–37 ms.
The total runtime difference varied with route order, including a negative
difference for the Rust prepared-first process. The geometry and strict graph
dominated the profile. On the full Rust route their changing-frame medians
were 0.66 s and 1.04 s, respectively. The mesh contributed 0.26 s and local
residence 0.21 s within geometry. Raw assembly after the strict graph
contributed 0.45 s. The observed effects leave the prepared route as a
benchmark experiment.

Across the seven successive frame pairs, 43–71 carriers appeared and
40–70 disappeared. Physical classification between protein frames has no
independent correspondence reference in this series. In particular, the
default lining-overlap heuristic produced 32 candidate splits and 36
candidate merges. These proposals arise from overlapping atom sets.
Classifying them as physical events requires independent correspondence and
connectivity evidence. The wider matched
ensemble case remains with [Forgejo #154](https://git.uibcdf.org/MolI/topomt/issues/154).

### Neighbor boxes with a displacement allowance

A Python prototype stored lists of atoms in boxes at the first frame.
To enclose the current candidate sphere at a corner, use
$\lfloor\sqrt{U+W}\rfloor$ in the current integer lattice, where $U$ is
the support's corner power bound and $W$ the maximum squared expanded radius.
Transform to a common lattice and add twice the maximum per-coordinate
displacement from the first frame. Both the corner and any candidate atom
can move by that maximum. When a cached box no longer encloses the required
extent, rebuild it with a buffer of 0.015625 nm. Test powers at the current
coordinates and preserve their ordering. This reuses atom lists while
recomputing the geometric decisions.

All 6,802 ordered support candidate sets and the full frame fingerprints
matched. Over the seven changing frames the prototype reused 16,948 corner
boxes and rebuilt 88. The enlarged candidate lists took 3.66 s to process
across those frames, compared with 0.97 s for the existing full corner-row
cache on crambin. The prototype stays outside the query. Larger selections
and more selective indexes require their own comparison.

## Replay

```bash
record=devguide/DFND/corrections/changing_frames_2026_12_03.json
python -m devtools.benchlab.trajectory_frames --flip-control --check "$record"
python -m devtools.benchlab.trajectory_frames --check "$record"
python -m devtools.benchlab.trajectory_frames --prepared-first --check "$record"
python -m devtools.benchlab.trajectory_frames --rust-library "$dfn_clip" --workers 2 --check "$record"
python -m pytest tests/test_dfnd_trajectory_frames.py tests/test_dfnd_lineage.py
```

OpenMM reporter receiving has an existing six-particle smoke test. Protein
simulation throughput, sampled-trajectory continuity and imaging under
periodic boundary conditions are separate qualifications.
