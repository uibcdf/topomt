# Two larger reference-validator performance fixtures

Owner: [TopoMT #76](https://github.com/uibcdf/topomt/issues/76).
Base: `88c15de5b31fd2fb179915c91965f89a4fe7d304`.
Status: **paused at the maintainer's request — 2026-11-16 UTC**.
Read the [local pause and restart checkpoint](../../checkpoint_2026_11_16_github_pause.md)
before resuming. Do not contact `origin`/GitHub or restart calculations during
the pause. No matched worker benchmark has been executed for these cases.

| Case | Locally checked source cells | Complete reference | Worker benchmark |
| --- | ---: | --- | --- |
| `blind_well_d8_r6` | 172/172 | Accepted: one region, one free hull patch, 1012 signed face pieces, original total/per-region k=24 request resolved. | Not started. |
| `blind_well_d12_r6` | 209/209 | Not started; cell completion alone gives no global count or volume. | Not started. |

Both source-cell phases finished normally; no calculation remains running.
The d8 reference takes 76.935 s on one CPU, including 61.708 s geometric
admission/frontier and 13.383 s integration. More atoms have not produced more
parallel pieces than the older dumbbell Model's 2962. Retain this observation;
the future matched benchmark must measure the actual phase split.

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
and all older evidence remain intact. GitHub issue publication is currently
unavailable: the connector returned HTTP 403 with an account-suspended response.
Local work and a concrete handoff remain possible; no issue update is claimed.

`paused_work.zip` / `paused_work_manifest.json` retain both exact Models/inputs,
the original PDB bytes, all 25 source-cell checkpoint bundles and the complete
d8 proposal/reference/phase receipts at their original repository-relative paths.
Every archive member was verified before removing duplicate working case trees.
Restore this archive before continuing with the construction helpers; the pause
checkpoint provides the verified, non-overwriting restoration sequence.

`execution_drivers.zip` / `execution_drivers.json` retain all eight temporary
helpers with verified hashes. Worker/freeze/run/package helpers are unexecuted
drafts for this new panel; construction/scout/monitors were used. The future
evidence test is retained as `drafts/test_reference_validator_larger_systems.py.txt`
outside active test collection until its required plan/archive/results exist.
`pause_inventory.json` binds the case archive, complete local prefixes and exact source;
`pause_qualification.json` records closeout checks and deferred evidence. These
are preservation/checkpoint records, not a completed receiving capsule.
