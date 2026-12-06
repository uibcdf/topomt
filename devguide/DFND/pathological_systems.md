# Historical DFND pathological systems

Recorded on 2026-05-22. This document retains early failure hypotheses and
observations that complement the synthetic battery in
[`synthetic_benchmarks.md`](synthetic_benchmarks.md). The linked BenchLab units
give the independently checked outcomes for the frozen inputs and query
profiles that have been revisited.

The historical regression markers in `tests/test_dfnd_pathological.py` record
the original query behavior. Generators are in `topomt/dfnd/synthetic.py` and
PDBs are catalogued under `topomt/data/synthetic/pathological_*.pdb`.

These ground the abstract limitations in [`known_limitations.md`](known_limitations.md)
with concrete, reproducible cases. F1–F8 below were the first set; a systematic
second sweep over untested mechanisms (numerical thresholds, anisotropy, topology,
input hygiene, packing density) follows further down, together with the
robustness checks that DFND passes.

The results below document the original query. At 1.4 Å on the same frozen
catalog PDBs, the checked strict query now resolves the
[deep well](../../docs/content/benchlab/synthetic/deep_narrow_well/index.md) as
one pocket and the [long pore](../../docs/content/benchlab/synthetic/long_pore/index.md)
as one channel with two mouths. Those profiles supersede F1 and F2 for the
specified strict query and probe radius.

## F1 — Deep narrow concavities fragment

`blind_well(well_radius=3, depth=14)` → **5 pockets** (should be **1**).

A deep, narrow blind well is segmented into a stack of pockets along its depth
instead of one pocket. The single-scale residence/transit decomposition cannot
keep a long narrow concavity whole: local residence maxima along the lumen become
separate components. Real impact: deep grooves and narrow tunnels will be
over-counted and their volume split.

## F2 — Long thin channels lose through-connectivity

`slab_with_pore(pore_radius=3, thickness=14)` → **2 pockets, 0 channels** (should
be **1 channel** with 2 mouths).

A long thin pore is not recognised as a single through-channel. The resident
chain through the narrow lumen does not stay connected end to end, so instead of
one `channel` joining both faces, DFND reports two separate
one-mouth pockets. Real impact: long pores/tunnels (ion channels, transport
pathways) may be missed as channels — the most worrying failure for the
"connectivity" story that is supposed to be DFND's strength.

## F3 — Historical flat-slab observation

The [lattice slab study](../../docs/content/benchlab/synthetic/flat_slab/index.md)
establishes one physical interstitial void in each of 25 cells at 1.4 Å.
The same atomic model is fully covered at 2.2 Å. The earlier run found
eight voids and two pockets. Its interpretation of all gaps as false
positives assumed a continuous solid wall. It also observed a change in
counts at 3.5 Å lattice spacing. The exact reference establishes the
probe-accessible regions for the frozen 4 Å lattice. The relation between
packing gaps and selected molecular features belongs to a separate study.

## F4 — Openings and public families on the cubic lattices

The historical query returned different family counts at 1.4 Å for
`hollow_cube(jitter=0.0)` and `hollow_cube(jitter=0.1)`. The original
diagnosis attributed the difference to coplanarity and cosphericity (WP4).

The [regular lattice](../../docs/content/benchlab/synthetic/pathological_perfect_cube/index.md)
and the [displaced lattice](../../docs/content/benchlab/synthetic/pathological_jittered_cube/index.md)
both give one connected region and one hull opening at 1.4 Å in the strict
query. At 0.4 Å both match all 49 independently checked openings. Forty-eight
occur in corresponding windows on the three sampled faces. At the smaller
probe the public class depends on the carrier boundary. The regular lattice
has zero nonpermeable boundary carrier faces and gives a `Percolating` with
no `Mouth` children. The displaced lattice has 19 such faces and gives a
`Channel` with 49 children. Each model retains all its physical openings in
the strict region graph. This pair establishes sensitivity of the public
family on the tested models with matching region-to-opening incidence.

## F5 — Two bodies and their joint observation hull

The early `two_balls(ball_radius=6, gap=8)` run reported a **~485 Å³ pocket** in
the gap. The original notes interpreted this as a false positive for an
individual-body search.

On the frozen PDB, the [strict study](../../docs/content/benchlab/synthetic/pathological_two_balls/index.md)
certifies four transverse paths from the gap center to a single opening on the
joint hull at 1.4 and 3.8 Å. The opening spans 17 hull planes. One `Pocket` is
the expected topological classification in this domain. Individual-body
concavities and [interfaces](interfaces.md) require their own body assignment
and geometric interpretation.

## F6 — The same cavity is classified differently by sampling density

`hollow_sphere(R=10)` at fixed probe 1.4, varying only `wall_spacing`:

| wall spacing | DFND family |
|---:|---|
| 3.0–4.0 Å | void |
| 4.3 Å | pocket |
| 4.6 Å | channel |

The **same geometric cavity** is called a void, a pocket, or a channel depending
only on how densely its wall is sampled — sparser walls leak the probe through
gaps that denser walls seal. This is arguably the most consequential failure:
real structures have non-uniform atomic density, so the void/pocket/channel call
can hinge on local sampling rather than on shape. Robustness here likely needs
the gate test to consider the *surface* a wall represents, not just its sampled
atoms.

## F7 — Historical thin-gap observation

The early parallel-plate run reported four voids and five pockets. Calling
the voids false assumed continuous walls. The [frozen plate study](../../docs/content/benchlab/synthetic/parallel_plates/index.md)
certifies 21 enclosed regions at 1.4 Å. At 0.3 Å the probe crosses the
connected midplane and the central region has 63 distinct openings.

## F8 — Cavity volume is overestimated by ~40%

`hollow_sphere(R=10)` void: `volume_solvent_estimate` ≈ **3110 Å³** vs analytic
empty inner ball `4/3·π·(10−1.88)³` ≈ **2243 Å³** → **+39%**.

The solvent volume estimate significantly overshoots the analytic empty volume.
Any quantitative volume claim is currently unreliable at the tens-of-percent
level. (The estimate sums tetrahedral content that reaches past the
solvent-accessible inner ball; it needs calibration against analytic shapes.)

## F9 — Historical loss of thin-tube continuity

`cylinder_tube(tube_radius=2.5)` → 2 pockets, **0 channels** (should be **1
channel**); at `tube_radius=3.0` it even produces a spurious void. Distinct from
F2 (which is about *length*): here it is *thinness*. A lumen near the residence
threshold cannot hold a connected resident chain, so the channel collapses into
pockets. Worse, the `nonresident_passage` family — defined precisely for a
passable-but-not-residable lumen — never appears, so there is no fallback class.
The radius family is catalogued as distinct PDBs (`pathological_thin_tube_r20`
→ nothing, `_r25` → pockets, `_r30` → a spurious void, `thin_tube_r35` →
recognised channel) so the failure-to-success progression is visible.

The [exact study of the frozen 2.5 Å tube](../../docs/content/benchlab/synthetic/pathological_thin_tube_r25/index.md)
places complete exclusion at the historical 1.4 Å probe. At 0.5 Å a checked
path connects the two ends. Both strict backends
match the exact partition across the tested radii. This evidence qualifies
the 2.5 Å input and its tested probes.

The [2.0 Å tube](../../docs/content/benchlab/synthetic/pathological_thin_tube_r20/index.md)
is fully excluded at 1.4 Å. The
[3.0 Å tube](../../docs/content/benchlab/synthetic/pathological_thin_tube_r30/index.md)
has three physically enclosed regions at that probe. The
[3.5 Å tube](../../docs/content/benchlab/synthetic/thin_tube_r35/index.md)
has a continuous region reaching both ends. Independently checked paths at
smaller probes and enclosed regions at larger probes give the transitions
for each frozen model.

## F10 — Physical openings in a sparsely sampled hemisphere

The early `hollow_sphere_patchy(sparse_fraction=0.6)` run reported a channel and
used the nominal closed shell as the expected `Void`.

For the [frozen atomic-ball geometry](../../docs/content/benchlab/synthetic/pathological_patchy_sphere/index.md),
the independent reference certifies one interior region with seven hull openings
at 1.4 Å and four at 2.2 Å. Four close, and one of the three that retain free
area splits. The strict family follows these openings. A model of a continuous
closed surface would supply a different steric geometry.

## F11 — Classification depends on the radius model

The [paired shell study](../../docs/content/benchlab/synthetic/mixed_radii_shell/index.md)
checks the actual radii at 1.4 Å on the same 68 centers. Four openings with
mixed radii become one with uniform argon. The independent topology and
strict DFND agree on both assignments. The earlier local gate observation
below retains its historical scope.

On the **same coordinates**, different per-atom radius distributions reclassify
the cavity as void / pocket / channel (`R_gate` is exact only for equal radii;
the plane of centres stops being a mirror plane when radii differ). Real atoms
have fixed element radii, so this is not a daily failure — but it shows the gate
is sensitive to the radius model and that mixed-radius gates are not exact.

PDB has no radius field, but mixed radii are encoded by **element**: the
catalogued `pathological_mixed_radii_shell.pdb` uses noble gases of different vdW
radius (He 1.40, Ne 1.54, Ar 1.88, Kr 2.02, Xe 2.16) so a reader re-derives the
per-atom radius from the element symbol — the system survives a PDB round trip and
classifies differently from a uniform-argon wall on the same coordinates.

Genus blindness (a cavity wrapping an interior island reported as one simple
void) is pinned by `test_void_with_island_is_still_one_void` in the success
suite — it is a documented "does not capture", listed below.

## Second sweep — systematic mechanism coverage

A deliberate pass over mechanisms not yet probed. Most fragment or mis-classify;
a few are handled (see the next section). Pinned in `test_dfnd_pathological.py`.

**Numerical / threshold robustness**
- **Marginal residence flicker.** A tetrahedron sized so `R_residence ≈ probe`
  (edge 5.4 → 1.43) flips resident/non-resident under a 0.2 Å jitter (resident in
  6/10 seeds). The cavity exists or not depending on noise.
- **Marginal gate flicker.** A sphere whose wall gate sits at the probe threshold
  (spacing 4.2) is classified void / pocket / channel depending only on the seed.
  The [frozen-shell study](../../docs/content/benchlab/synthetic/marginal_gate_sphere/index.md)
  certifies distinct physical transitions as the probe grows. The region
  splits while both openings remain free. The smaller region and its opening
  then disappear at the upper test radius. This qualifies the strict profiles
  on the frozen PDB. The earlier observation covers a series of jittered inputs.
- **Probe-dependent component counts — needs_review, #188.** The historical
  observation is 2 significant native domains at 1.4 Å and 5 at 2.0 Å. An
  increase alone does not establish spurious fragmentation: shrinking physical
  free sets can split. The new independently referenced dumbbell connects its
  named anchors at 1.4 Å and separates them at 2.2 Å. Diagnose the original five
  supports before reusing this observation as a current limitation; #187 owns
  the joint review and #188 this specific interpretation. Earlier wording
  called the increase intrinsically spurious; that inference is withdrawn.
  The 2026-11-12 joint review renames the guard to
  `test_retained_dumbbell_domain_counts_increase_with_probe`, retaining its
  numerical observation while removing the misleading failure diagnosis.

**Anisotropy / segmentation (more of disease 1)**
- **Oblate cut.** The [flattened cavity](../../docs/content/benchlab/synthetic/oblate_void/index.md)
  has two independently separated voids at 1.4 Å. At 2.2 Å expanded balls
  cover the entire hull. This resolves the classification of the frozen
  input in both strict backends.
- **Tapering cone.** The historical run produced several pockets. The
  [tapered tube study](../../docs/content/benchlab/synthetic/conical_channel/index.md)
  certifies one opening and two free regions at 1.4 Å, with the narrow end
  blocked. Strict DFND identifies the pocket and the separate void.
- **Star/branched void** → lobes fragment; the core void is not even dominant.
- **Toroidal cut.** The early local-capacity result included two voids.
  The [toroidal study](../../docs/content/benchlab/synthetic/toroidal_void/index.md)
  certifies 12 enclosed regions at 1.4 Å. At 0.53 Å one of 89 enclosed regions
  contains a verified loop around the covered axis. Strict DFND matches both
  partitions. The winding check is an independent reference observable.
- **Pocket-in-pocket** → over-segments into many flat pockets, no hierarchy.
- **Catalog U-shaped cut.** The earlier interpretation assumed two openings
  on the upper face. Exact checks find one basal opening and one enclosed
  region at 1.4 Å. The companion open lattice control certifies one channel
  with two separate mouths on the upper face. [Catalog case](../../docs/content/benchlab/synthetic/u_channel/index.md) ·
  [Open U control](../../docs/content/benchlab/synthetic/open_u_channel/index.md)
- **Edge cavity.** The earlier local-capacity run produced several pockets.
  The [corner study](../../docs/content/benchlab/synthetic/edge_cavity/index.md)
  certifies one connected opening and one pocket at 1.1 and 1.4 Å. At the
  smaller radius one mouth spans three hull planes.

**Robustness / input hygiene**
- **Isolated outlier atom.** Appending one atom 100 Å away spans huge Delaunay
  slivers and creates a phantom pocket — the result is not robust to outliers.

**False-positive rate at scale (the headline number)**
- **Loosely packed blob** (`min_separation = 3.8 Å`) → many phantom voids,
  **~70–115 spurious features per 1000 atoms**. The rate is a *steep* function of
  packing: at vdW contact (`3.0 Å`, atoms overlapping) it drops to **zero**. This
  both quantifies the noise risk and supports the hope that real structures
  (atoms in contact) mitigate it — but the margin is a knife-edge.
- **Coarse-grained shell** (few large beads) → a closed cavity leaks and reads as
  open: the low-resolution / CA-only realistic case of the sampling disease.

## Robustness checks that PASS (mechanisms DFND handles)

Pinned as passing tests, so a regression that breaks them is caught:

- **Epsilon-stable.** Classification is unchanged across `epsilon` 1e-9 … 1e-2.
- **Extreme probes degrade cleanly.** A too-large probe (8 Å) vanishes with no
  junk; a 5 Å probe still reports the void.
- **Thin septum holds.** A 1 Å internal wall keeps two chambers as two voids (no
  bleed-through) — the inverse of the fusion failures.
- **Dense packing is clean.** At vdW contact a solid blob yields zero spurious
  features.

## Watch list (not yet pinned as clean failures)

- **`surface_concavity` unreachable.** Every shallow dent tried so far
  classifies as a `pocket` (a resident ball always fits); the provisional family
  has no synthetic ground-truth case yet.
- **`degenerate_subprobe` unreachable.** Like `nonresident_passage`
  (see F9), this raw family has no end-to-end synthetic case that produces it.
- **A direct `R_gate` mixed-radius probe.** F11 shows radius sensitivity at the
  system level; a 3-atom gate with very unequal radii compared against a
  Monte-Carlo largest-passing-disk would quantify the approximation error in the
  primitive itself.

## Failure families (summary)

~25 pinned failures (plus 4 passing robustness checks) cluster into four
underlying diseases:

1. **Fragile single-scale segmentation** — deep well, long pore, thin gap, thin
   tube, oblate slit, tapering cone, star void, toroidal void, pocket-in-pocket,
   U-channel, edge cavity: long/thin/deep/branched/nested features fragment or
   collapse. *By far the most pervasive disease — almost every non-trivial cavity
   over-segments.* The likely fix is probe-sweep persistence + watershed merging.
2. **Dependence on sampling / packing, not geometry** — flat slab, perfect
   lattice, global wall density, local sparse patch, coarse-grained shell, and the
   loose-packing false-positive rate: the answer follows how the surface is
   sampled. *The biggest threat to real-system transfer* — but the packed-blob
   experiment shows it largely vanishes at vdW contact, which real structures have.
3. **Numerical / threshold instability** — marginal residence, marginal gate,
   non-monotone probe response: near a threshold the answer flips with noise or
   probe.
4. **Uncalibrated quantification, radius model, bodies & topology** — volume
   +40%, radius-dependent class, joint-hull interpretation, outlier sensitivity,
   genus blindness.

## How to use these

When working on segmentation, degeneracy, or filtering: run
`pytest tests/test_dfnd_pathological.py`. A test that flips from passing to
failing means the corresponding failure mode has changed — update the assertion
to the new (hopefully correct) behaviour and note it here. Add new pathological
systems freely; failures are more informative than successes.
