# Legacy checkout retirement

Date: 2026-11-20. This completes the local cleanup after the
[Forgejo receiving](forgejo_receiving_2026_11_20.md). The maintainer explicitly
authorized removing the previous checkout and redundant historical temporaries,
accepting any impact on the retired `molsyssuite@uibcdf_3.14` development
environment. The environment itself was not removed.

## Current state

`/fast_data/home/liliana/repos@uibcdf/topomt` has been deleted. Continue in
`/fast_data/home/liliana/repos@MolI/topomt`, using `MolI_dev@3.14` and Forgejo.
GitHub remains unavailable and was not contacted. Do not use the former checkout
as a restoration source or interpret historical absolute paths as live locations.

Before removal, the receiving checkout contained all **696 commits reachable
from the old refs**, and every old ref's object was available locally. The
integration commit is `f36d4bc684ff6f2aa885460c5a485ff68dfee943`. The old checkout
had no additional registered worktrees, mounts or untracked files. Its only
tracked modification, generated `topomt/_version.py`, remains backed up with its
patch under the private receiving directory.

The prior full receiving/readback preserved **53,065 files/symlinks and
6,857,762,116 bytes**. Retirement checked source/destination metadata, complete
coverage of the research roots and all nine symlink targets; it did not repeat
the full byte readback. No current checkout symlink, Git pointer/alternate or
active-environment editable binding pointed into the old tree. Isolated imports
also loaded no mappings from it. A bounded visible-process check found no cwd
inside the old checkout; that observation is not a global dependency guarantee.

## Cleanup and retained evidence

The old clone's regenerable project bytecode, tool caches, documentation build
and egg-info disappeared with that clone. Five redundant
`assets_attempt_*_partial.jsonl` receiving inventories were also deleted from
the active checkout, totaling **47,244,988 bytes**. Every partial row was checked
against the definitive inventory before deletion, including hashes, modes and
symlink/preservation fields.

The definitive `assets.jsonl`, transfer/failure receipts, logs, receiving drivers,
original version snapshot, research outputs, external source/build trees and
frozen validator evidence remain. Their location is
`.cache/forgejo_receiving_2026_11_20/` and the original received relative paths.
The definitive inventory SHA-256 remains
`0c06706cbd19da6a4b1b741c2efb07791641869bf94c99676cfd9e34bc1406ee`.
Historical receiving receipts are unchanged: their statement that the old clone
was preserved describes receiving, before this authorized retirement.

## Checks after removal

An isolated import with the explicit `MolI_dev@3.14` interpreter resolves TopoMT
to this checkout, and MolSysMT/PyUnitWizard to their `repos@MolI` sources.
Editable metadata agrees; `pip check` passes. Eleven selected existing tests
pass: seven extended-envelope controls and four native/public controls covering
the tetrahedron's two unit policies, changed-input rejection and empty
`Topography`. The bounded test process takes 15.323 wall seconds, 15.288 CPU
seconds and 293,396 KiB peak RSS, with one CPU and a 2 GiB address-space limit.

The [versioned retirement summary](evidence/forgejo_retirement_2026_11_20.json)
fingerprints the private preflight, removal, cleanup and post-removal receipts.
This is filesystem/environment continuity evidence. The unfinished larger-case
benchmark, complete d12 reference, scientific admission, original-provider
requalification, full suite and public/installed support matrices retain the
scopes and owners in the receiving checkpoint. No scientific behavior changed.
