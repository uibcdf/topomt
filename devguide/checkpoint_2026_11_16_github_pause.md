# Local pause and restart checkpoint

**Historical checkpoint; internal continuation authorized on 2026-11-20.**
The [Forgejo receiving checkpoint](forgejo_receiving_2026_11_20.md) supersedes
this document's blanket operating pause for the new internal checkout and
`MolI_dev@3.14`. GitHub remains blocked. The original pause, numerical inputs,
source/runtime requirements and unfinished scientific work below are preserved
as dated evidence; their old absolute checkout paths identify that execution.

Recorded 2026-11-16 UTC (2026-11-15 in the maintainer's local timezone).
**Status: paused at the maintainer's explicit request.**

## Operating instruction

The maintainer reports a GitHub account suspension. Do not contact `origin`,
fetch, pull, push, publish issues/comments, inspect remote CI or retry the GitHub
connector while this pause is active. No remote operation is needed to receive
this checkpoint. Resume development and remote interaction only after the
maintainer confirms that the situation is resolved and asks to continue.
Local inspection, preservation and checkpoint checks are the closeout scope.

The last source-construction process finished normally during the interruption.
Its terminal was collected with exit 0. There is no remaining validator job,
worker pool, scheduled retry or benchmark orchestrator from this work.

## Repository and environment

- Checkout: `/fast_data/home/liliana/repos@uibcdf/topomt`.
- Baseline commit before the interrupted task: `88c15de5b31fd2fb179915c91965f89a4fe7d304`,
  `test(validation): qualify bounded four-worker analytic verification [skip ci]`.
  This is a local identity; no remote freshness was checked during closeout.
  A later local checkpoint commit is identified by local `git log`; the baseline
  above is not a claim about the final checkout's HEAD.
- Routine Python: `/fast_data/home/liliana/miniconda3/envs/molsyssuite@uibcdf_3.14/bin/python`,
  Python 3.14.10. No dependency/environment change was made for this work.
- The pre-existing edit to `topomt/_version.py` is maintainer-owned. Preserve
  its bytes and leave it outside the checkpoint commit. Its SHA-256 is
  `d76f39e77bb54929c2d4a02f55ec04d61534ec09df776d2fe89ef731626a88b5`.
- Authorized development uses direct local commits carrying `[skip ci]`.
  Remote publication and remote qualification remain deferred. Do not infer
  public delivery from a local commit or a local green check.

## Scientific baseline already delivered before this pause

The [current validator checkpoint](DFND/reference_validator_checkpoint.md) and
[BenchLab report](../docs/content/benchlab/synthetic/reference_validator_report.md)
retain the complete source/evidence history. In particular:

- All nineteen original numerical profiles have independently checked topology
  and certified total/per-region k=24 precision. The older query-only and
  range-based attempts are historical, not the latest completion state.
- The [expanded panel](evidence/reference_validator_analytic_panel_v1/README.md)
  receives those nineteen profiles and 25 controls in serial/two-worker modes.
- The [four-worker pilot](evidence/reference_validator_four_worker_v1/README.md)
  receives three fresh repetitions per mode on the original tetrahedron,
  closed-shell and dumbbell 1.4 angstrom Models, plus 25 four-worker controls.
  Its 80 commands include further independent shared serial reading.
- Four workers modestly improve the two larger original profiles; direct serial
  remains the default. These observations do not qualify general scaling,
  protein/public/installed execution or source-construction parallelism.

Native DFND/public qualification #181, physical boundary #180/#184, five-domain
diagnosis #188, canonical native receiving #76/#60 and broader #16 remain
separate. No scientific limitation was resolved or comparative card changed
in the interrupted larger-workload task. No new DFND notebook unit, provider
execution or protein characterization was selected.

## Interrupted task: two larger benchmark inputs

Owner: existing [TopoMT #76](https://github.com/uibcdf/topomt/issues/76), with
the [performance plan](DFND/reference_validator_performance_plan.md).
The maintainer requested two systems larger than the 94-atom `dumbbell` for
the worker benchmark. The selected existing catalog inputs and all work are in
[the larger-system evidence directory](evidence/reference_validator_larger_systems_v1/README.md).

| Case | Atoms | Source cells saved | Complete independent topology/volume reference | 1/2/4-worker benchmark |
| --- | ---: | ---: | --- | --- |
| `blind_well_d8_r6` | 172 | 172/172 | Complete: one free region, one free hull-boundary patch, 1012 signed face pieces; total and per-region precision resolved. | Not started. |
| `blind_well_d12_r6` | 209 | 209/209 | Not started. A complete local cell inventory alone supplies no accepted global topology, component count or volume. | Not started. |

Both Models retain every original PDB atom row. Exact decimal angstrom
coordinates are divided by ten into rational nm; radii are 1.88 angstrom and
probe radius is 1.4 angstrom. The finite domain is the independently certified
closed hull of all centers. Contact exclusion is strict. `input.json` records
each PDB hash, atom-serial mapping and numerical interpretation. These Models
must not replace older received-binary64 Models or acquire their provenance.

The request is absolute error `V(domain)/2**24` and relative error `1/2**24`,
for the total and every region, with 128 dyadic bits. Decimal/binary64 input
differences and different geometry prevent attributing cross-case timing changes
to atom count alone. The unverified SciPy scout overestimated parallel face work:
the checked d8 frontier has 1012 pieces, versus 2962 in the older dumbbell Model.
Keep this observation; do not select only inputs that show favorable speedups.

Saved command costs include initialization, local checking, persistence and, on
resume, prefix reconstruction. They are not pure clipping times:

| Case | Exact Model/hull command s | Two source-cell phases, summed s | Initial complete reference command s |
| --- | ---: | ---: | ---: |
| `blind_well_d8_r6` | 2.823 | 314.959 | 76.935 |
| `blind_well_d12_r6` | 7.072 | 405.023 | Not executed. |

For d8, measured reference phases include 61.708 s admitting complete geometry
and frontier, and 13.383 s integrating its pieces. These one-shot preparation
measurements are not matched serial/parallel benchmark results.

## Local changes and qualification

The interrupted task changes only the developer validator's finite capacity:

- `power_contracts.py`: default/hard atom ceiling 128 -> 256 and default/hard
  clipping/constraint budget 50000 -> 131072.
- `hull_model.py`: default/hard center ceiling 128 -> 256.
- `__main__.py`: hull CLI default agrees with 256 centers.
- The developer README describes that capacity and its limits.

Other supporting-plane, vertex, edge, hull-facet/triple, analytic-face-piece,
precision, memory, CPU, worker and deadline limits are unchanged. In particular,
the analytic total frontier still has a 4096-piece ceiling and each advance
still admits at most 4096 pieces. Do not raise an unrelated limit preemptively.
Old certificates retain their explicit smaller limits; old source-bound work
requires its recorded source/runtime. The 51-module current source is frozen
in `construction_source.zip` and identified by `construction_source.json`.

Test-first evidence retains the expected initial atom-budget failure and a
94-test pass. The checkpoint's updated source/reporting selection passes 97
tests; Ruff check/format and mypy on 51 validator modules also pass. The active
[extended-envelope tests](../tests/test_reference_validator_extended_envelope.py)
also protect a fresh current-reader comparison with every mathematical field
of a legacy tetrahedron receipt. Checkpoint closeout results are recorded in
`pause_qualification.json` and its raw bounded test/lint/type-check receipts.
No full suite, Python/platform matrix, installed/public artifact, hosted docs
or remote CI is claimed. Broader executable qualification is deferred under #16;
larger-workload scientific/benchmark completion remains #76.

The larger-benchmark evidence tests were only drafted and require a future
`receiving.zip`, frozen plan and twenty completed commands. They are preserved
as `drafts/test_reference_validator_larger_systems.py.txt`, outside active pytest
collection. Restore them to `tests/` when their actual evidence exists; do not
claim their assertions have passed or leave a missing-fixture test active.

## Retained artifacts and restart tools

`paused_work.zip` / `paused_work_manifest.json` retain the complete case state
at its original repository-relative paths: `cases/<case>/model.json`,
`input.json`, all 25 source-cell checkpoints including final `cells_0172` and
`cells_0209`, and d8's topology proposal, symbolic certificate, accepted reference
and phase receipts. Both original PDB files are included too. Every archived
byte was verified before removing duplicate working case trees; restore them
before invoking the construction helpers. Earlier partial prefixes assert no
global count. Raw command logs/resource records remain next to the evidence
README. Integrity checking is distinct from fresh mathematical proof checking.

`execution_drivers.zip` / `execution_drivers.json` preserve all eight owned
temporary Python helpers, with archive and member SHA-256. Construction, scout
and monitoring helpers were used; worker/freeze/run/package helpers are drafts
and were not executed for this new benchmark. `pause_inventory.json` identifies
retained artifacts, case archive members, exact source and complete local
inventories. Nothing needed
for resumption depends on a surviving `/tmp` file. No final `receiving.zip`,
benchmark `plan.json`, scaling table or speedup result exists for the new cases.

After the maintainer explicitly ends the pause, restore helpers without
overwriting another task's files:

```python
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

base = Path('devguide/evidence/reference_validator_larger_systems_v1')
archives = [
    ('execution_drivers.zip', 'execution_drivers.json', Path('/tmp')),
    ('paused_work.zip', 'paused_work_manifest.json', Path.cwd()),
]
for archive_name, manifest_name, root in archives:
    meta = json.loads((base / manifest_name).read_text())
    archive = base / archive_name
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == meta['archive_sha256']
    with ZipFile(archive) as saved:
        assert set(saved.namelist()) == set(meta['members'])
        for name, digest in meta['members'].items():
            relative = Path(name)
            assert not relative.is_absolute() and '..' not in relative.parts
            data = saved.read(name)
            assert hashlib.sha256(data).hexdigest() == digest
            destination = root / relative
            if destination.exists():
                assert destination.read_bytes() == data
            else:
                destination.parent.mkdir(parents=True, exist_ok=True)
                with destination.open('xb') as stream:
                    stream.write(data)
```

## Resume sequence after the pause

1. Read root/common/devguide instructions and this checkpoint. Preserve the
   maintainer's version edit. Verify `pause_inventory.json` and the 51 source
   hashes before trusting source-bound work; use the frozen source if current
   executable bytes changed. Do not automatically pull or overwrite local work.
2. Check shared-host RAM, swap activity, CPU load/pressure and existing work.
   No Slurm is selected. Keep one costly command at a time, niceness >=10,
   one CPU by default, explicit 2/4-worker comparisons only. Prior successful
   host checks do not reserve resources for a future run.
3. Review the archived draft helpers and complete the d12 reference first.
   From the repository root, with the recorded Python/environment:

   ```bash
   PYTHONPATH=. nice -n 10 python /tmp/topomt-larger-safe.py \
     --record devguide/evidence/reference_validator_larger_systems_v1/reference_d12_0_execution.json \
     --log devguide/evidence/reference_validator_larger_systems_v1/reference_d12_0.log \
     -- python /tmp/topomt-larger-build.py reference blind_well_d12_r6
   ```

   This reconstructs/admits the complete topology and integrates every signed
   piece. Preserve any failure; it is not zero volume or successful precision.
   The helpers use exclusive output paths: do not rerun completed d8 construction
   or overwrite a failed d12 attempt. Review and use a new attempt location if
   needed. Do not weaken precision or silently substitute another domain.
4. Only when both references pass, review and execute the draft freeze helper.
   Then run the two case blocks sequentially with the draft run helper. Planned
   modes rotate 1/2/4, 2/4/1, 4/1/2, giving eighteen solves plus two further shared
   fresh serial reads. Verify identical exact Models/requests/source, every
   mathematical field, actual task-worker counts and resource/priority records.
5. Retain preparation, geometric admission, integration, persistence and shared
   reading costs separately. Keep negative/inconclusive scaling and distinguish
   atom count from parallel work. Do not make a general speedup or zero-impact
   claim, change the serial default or extend native DFND scope from this task.
6. Review the draft packaging helper before execution. Verify every archive
   member and fresh extracted reader, then restore/complete the evidence tests.
   Run applicable geometry/parallel/resume/storage regression checks, Ruff,
   mypy, report/comparative checks and strict bounded local Sphinx rendering.
   Update source/laboratory/performance checkpoints and the public BenchLab/DFND
   scope together when there is a completed result.
7. Once GitHub access is restored and work resumes, update existing #76 with
   the retained evidence and disposition; do not create a duplicate issue.
   Keep #181/#180/#184/#188/#60/#16 scopes intact. Publish authorized `[skip ci]`
   local commits only then, preserving the remote history and local work.

The account interruption does not close #76 or any scientific issue. This
checkpoint records a deliberate pause, not a completed larger-system benchmark.
