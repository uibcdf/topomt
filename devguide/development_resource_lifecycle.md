# Development resource lifecycle

Apply the [MolSysSuite temporary-resource policy](../MOLSYSSUITE_GUIDE.md#temporary-development-resources)
to TopoMT development, tests, documentation, builds and provider comparisons.
[TopoMT #86](https://git.uibcdf.org/MolI/topomt/issues/86) owns the remaining
review of tools and retained resources.

## Choose a lifetime before creating a resource

- **Daily development.** Use `MolI_dev@3.14` on Ixtlilton. When an
  incompatibility, isolated qualification or reproduction requires a separate
  environment, record its purpose, owner, exact prefix, recipe or source
  revisions and next review. Keep persistent development and service
  environments while their use is identified.
- **One-off work.** Prefer a task-owned directory under the site's per-user
  scratch or `/tmp` for disposable builds, extracted files and tool caches.
  An ignored path inside the checkout is suitable for regenerable files needed
  only there. Use `TemporaryDirectory` or the tool's managed workspace when
  feasible and keep caller outputs and retained evidence outside it. The
  [memory profiler](../devtools/dfnd/profile_memory.py) shows how to scope
  scratch and tracing to the operation that owns them.
- **Repeated work.** Keep a cache when it saves work in an identified workflow.
  Use an ignored local path or a private, reusable location for user-specific
  tool and build state. Check the destination of any compatibility link before
  treating it as local scratch.
  Retire superseded entries when their last workflow or rollback need ends.
  The owner of a shared download or package cache coordinates its maintenance.
- **Retained evidence.** Keep exact artifacts, logs and checksums that still
  support a study, unresolved issue, handoff, reproducibility or release
  obligation. Use the [shared development data guide](shared_development_data.md)
  to select group or private storage. A directory named `.cache/` can contain
  compatibility links to these artifacts. Resolve its purpose and ownership
  before treating any path within it as disposable.

For disposable validation, use Python's `-B` to skip bytecode writes or
`PYTHONPYCACHEPREFIX` to keep bytecode in scratch. Use `NUMBA_CACHE_DIR` for
Numba compilation results, mypy's `--cache-dir` for type checking, and
pytest's `-o cache_dir=...` for a cache needed within the task. Give pytest a
new subdirectory for `--basetemp`. Point Sphinx's generated HTML and doctrees
to the task workspace, and use `CARGO_TARGET_DIR` for disposable Rust builds.
Give noninteractive Jupyter checks a writable `IPYTHONDIR` inside their
managed workspace.
Keep a warm cache for a controlled benchmark when it is part of the protocol
and record whether the measured run used it.

## Close the task on success or failure

1. Finish or stop the task's own processes and save any evidence still needed.
   Record the pinned inputs, artifact hash and location when the result must
   remain reproducible. Keep original package artifacts while their validation
   or publication still depends on them.
2. Inspect the exact resources the task owns. Check for active workers and
   kernels, human changes, references from other tasks and any need for rollback.
   Retire a confirmed disposable path after its last use. Preserve caller
   outputs, the shared development environment and resources owned by others.
3. For a disposable Conda environment, use its verified, inactive prefix.
   Close any owned notebook sessions using it and check their kernelspecs before
   removing an owned registration. Check the remaining prefixes and kernels
   after removal. Use Conda or the creating manager to retire the environment.

   ```bash
   conda env list
   jupyter kernelspec list
   conda env remove --dry-run --prefix "${retired_prefix:?Set the verified inactive prefix}"
   conda env remove --prefix "${retired_prefix:?Set the verified inactive prefix}"
   ```

4. Verify the removal and record the outcome for nontrivial resources in the
   task or issue record. For a retained resource, record its path, owner,
   concrete reason and next review date or event. Review it at that point and
   retire it after its last use. Record cleanup failures alongside any original
   error and give unfinished cleanup an owner. Scratch already removed by its
   managed lifetime needs no separate inventory entry.

Use exact paths rather than a machine-wide cleanup based on age, size or a
name prefix. Treat Conda's package cache as a separate resource. Installed
prefixes can share package files with it. Before calculating reclaimed space,
check the actual filesystem and account for hard links.

## Ixtlilton review on 2026-12-04

The active `MolI_dev@3.14` prefix supplied mypy, Sphinx, PlantUML and Graphviz.
PlantUML rendered a test SVG in a managed temporary directory. A separate
offline Conda check created an empty task-owned prefix, previewed its removal,
removed it and verified the scratch directory was gone.

| Resource | Observed size | Disposition and next review |
| --- | ---: | --- |
| `topomt-dev` | 2.9 GiB | Liliana owns the historical auxiliary prefix. The active environment now supplies the documentation and typing tools used by the recorded TopoMT checks. Confirm any remaining notebook, script or exact-reproduction use before retirement under [#86](https://git.uibcdf.org/MolI/topomt/issues/86). |
| `molsyssuite@uibcdf_3.14` | 5.3 GiB | Liliana's former development prefix. Confirm whether other MolSysSuite components or historical reproductions need it before retiring it. The [checkout retirement](forgejo_retirement_2026_11_20.md) covered the former TopoMT clone. |
| Checkout `.cache/` | 980 KiB | Compatibility links to retained datasets and private records. The [storage audit](shared_development_data.md) records their destinations and integrity checks. |

The two environment sizes are observations from `du`. Actual space reclaimed
depends on file sharing with other prefixes and package caches.

The [well and pore validation](DFND/notebook_laboratory_checkpoint.md#well-and-pore-strict-connectivity--2026-12-04)
used `topomt-dev` as the local source for Sphinx extensions absent from
`MolI_dev@3.14`. Verify those extensions in the selected documentation
environment before retiring the auxiliary prefix.
