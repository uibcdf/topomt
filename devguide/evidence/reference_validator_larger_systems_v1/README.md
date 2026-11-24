# Two larger reference-validator performance fixtures

Owner: [Forgejo #41](https://git.uibcdf.org/MolI/topomt/issues/41)
(historical GitHub #76).
Base: `88c15de5b31fd2fb179915c91965f89a4fe7d304`.
On 2026-11-23, complete reference verification resumed in the Forgejo checkout
with `MolI_dev@3.14`. The
[pause checkpoint](../../checkpoint_2026_11_16_github_pause.md) records the
original workload, source bindings and completed prefixes.

| Case | Locally checked source cells | Complete reference | Worker benchmark |
| --- | ---: | --- | --- |
| `blind_well_d8_r6` | 172/172 | Accepted: one region, one free hull patch, 1012 signed face pieces, original total/per-region k=24 request resolved. | Nine matched solves and one fresh saved read accepted. |
| `blind_well_d12_r6` | 209/209 | Accepted: one region, one free hull patch, 1433 signed face pieces, original total/per-region k=24 request resolved. | Nine matched solves and one fresh saved read accepted. |

Both source-cell phases finished normally before the pause.
The d8 reference takes 76.935 s on one CPU, including 61.708 s geometric
admission/frontier and 13.383 s integration. More atoms have not produced more
parallel pieces than the older dumbbell Model's 2962. Retain this observation;
the matched benchmark below measures the actual phase split.

The d12 complete reference uses the archived 209-cell prefix and the same 51
validator source modules. The independent checker accepts one connected region
with one free hull patch. The certified total is approximately
`0.6798033351424527 nm³`. The exact lower and upper bounds are in the
[manifest](d12_complete_reference.json) and
[reference capsule](d12_complete_reference.zip) with the Model, symbolic
certificate, untrusted proposal and bounded execution receipt. The one-CPU
reference takes 144.016 wall seconds, 122.128 waited CPU seconds and 48,764 KiB
peak child RSS. Complete topology and frontier admission take 113.152 wall
seconds and integration takes 25.784. These are reference construction
measurements. The matched benchmark uses separate fresh processes.

## Matched results

The [frozen plan](plan.json) runs three fresh solves per worker count and one
further independent serial read per system. All 20 commands accept every
mathematical field and the original total and per-region precision requests.
The 2- and 4-worker modes report the requested number of processes doing
numerical tasks. The checksum-verified [capsule](receiving.zip) holds all input,
source, protocol, arithmetic and resource records. The
[manifest](capsule_manifest.json) lists the exact member digests and the
[receiving index](receiving_index.json) records each phase and worker count.
An additional fresh d12 read from the extracted capsule agrees with all
nine saved configurations. The [closeout receipt](receiving_checks.json)
and [raw checks](receiving_checks.zip) retain that replay, 25 passing tests,
the static checks and the verified local BenchLab HTML downloads.

The [full timing table](table.md) reports elapsed medians and observed ranges.
Four workers reduce median total elapsed time relative to serial by 10.0%
on d8 and 8.6% on d12. Relative to two workers the reductions are 6.27% and
4.67% respectively. Elapsed ranges overlap across d8 modes. The d12 ranges
are separated in this batch. The three repetitions per mode describe the
observed behavior of these fixed models on this host.

Geometry and frontier admission account for 58.9–60.5 s of the phase medians
on d8 and 85.6–86.7 s on d12. Four workers reduce median integration from
12.4 to 5.9 s on d8 and from 17.8 to 8.1 s on d12. The serial geometry cost
limits the total improvement. Four workers use approximately 5.0% and 5.5%
more median waited CPU than serial on d8 and d12 respectively. Serial remains
the routine mode. These results qualify verification of the two fixed saved
proofs. General scaling and source construction keep separate gates.

The 20 benchmark commands take 1786.640 bounded wall seconds and
1862.315 waited CPU seconds. The largest sampled aggregate RSS is 159.48 MiB
and the least sampled available host RAM is 47.36 GiB. The run's monitor
additionally records swap-out and available-RAM decline, with stop thresholds
of 32 MiB/s and 256 MiB/s respectively. No sampled swap-out occurs during the
benchmark. Resource observations describe this batch and can miss brief peaks.

The maintainer selected two workloads larger than the 94-atom `dumbbell` to
examine explicit 1/2/4-worker execution. Existing synthetic catalog inputs
`blind_well_d8_r6` (172 atoms) and `blind_well_d12_r6` (209 atoms) are selected
only for independent reference-validator performance. This starts no native
DFND study unit, new provider execution or protein phase. Catalog labels and
the exploratory SciPy scout are not physical truth.

Every original PDB row remains present, including its source identity. Decimal
PDB coordinates in angstrom are converted exactly to rational nm by division
by ten. Each argon sphere has the catalog's explicit 1.88 angstrom radius; the
probe is 1.4 angstrom. The domain is the independently certified closed convex
hull of all centers, with strict contact exclusion. Inputs record PDB SHA-256,
atom serial mapping and exact numerical interpretation. Older Models using a
different radius or binary64 mapping are not interchangeable with these Models.

`scout.json` is an unverified workload estimate, not a topology result. It
compares potential finite facet work before committing to exact construction.
The default finite atom/center envelope rises from 128 to 256 rows and the
constraint budget from 50000 to 131072. Supporting planes, per-cell and global
vertices/edges, hull facets/triples, arithmetic precision and resource caps
remain bounded. The test-first failing attempt and subsequent 94-test pass
are retained. Checkpoint closeout additionally runs the current seven envelope
guards, original power-cell/hull/Model controls and reporting protocol: 97 tests
pass. This capacity expansion does not qualify arbitrary 256-atom
systems or general protein-scale execution.

Source cells are constructed/checkpointed sequentially under finite one-CPU
phases. Incomplete prefixes assert no global topology. The untrusted complete
proposal must receive complete independent checking and certified integration
before providing a reference. The request is domain volume / 2**24 absolute
error and 1/2**24 relative error for both total and every region, at 128 dyadic
bits. A benchmark must use identical Model, certificate, requests and source
across all modes. Any failed admission or resource exhaustion stays explicit.

The planned matched protocol has three fresh repetitions per mode, in rotated
order 1/2/4, 2/4/1, 4/1/2. Each case also receives a further fresh serial saved
read shared by its nine configurations. Producer/scientific imports are blocked
in timed verification. Construction, cold admission, integration, persistence,
shared reading and operational overhead are accounted separately. More atoms
need not imply proportionally more parallel work; actual signed face pieces
and geometry/integration fractions are essential to interpreting scaling.

One scientific command runs at a time, at niceness at least 10, with at most
four allowed CPUs. Parent address space is 2 GiB, CPU soft/hard limits 300/330 s,
and wall deadline 420 s. Workers retain 256 MiB each and the same total 120 CPU-s
pool allowance divided by their count; batches contain at most 512 pieces.
Host checks preserve at least 20% of physical RAM and 4 GiB, stopping own work
on pressure. Free memory is not reserved. Five-second process-group RSS samples
can miss short peaks and double-count shared pages. No zero-impact or universal
scaling claim follows from a bounded observation.

`construction_source.zip` freezes the initial construction source and drivers;
`construction_source.json` binds those bytes. Historical source-bound checkpoints
and all older evidence remain intact.

`paused_work.zip` / `paused_work_manifest.json` retain both exact Models/inputs,
the original PDB bytes, all 25 source-cell checkpoint bundles and the complete
d8 proposal/reference/phase receipts at their original repository-relative paths.
Every archive member was verified before removing duplicate working case trees.
Restore this archive before continuing with the construction helpers; the pause
checkpoint provides the verified, non-overwriting restoration sequence.

`execution_drivers.zip` / `execution_drivers.json` retain all eight temporary
helpers with verified hashes. They preserve the original drafts for the matched
benchmark and the construction, scout and monitoring scripts used at the pause.
The [active evidence test](../../../tests/test_reference_validator_larger_systems.py)
checks the completed capsule, rotated order, exact inputs, mathematical fields
and actual worker counts. The historical draft remains with the pause records.
`pause_inventory.json` binds the case archive, complete local prefixes and exact source;
`pause_qualification.json` records closeout checks and deferred evidence. These
are preservation/checkpoint records, not a completed receiving capsule.
