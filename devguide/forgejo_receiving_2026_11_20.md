# Forgejo checkout receiving and continuation

Date: 2026-11-20. This is the current operational continuation of the
[2026-11-16 pause checkpoint](checkpoint_2026_11_16_github_pause.md).
The maintainer explicitly resumed internal development using Forgejo and
`MolI_dev@3.14`; GitHub account recovery has not occurred.

**Cleanup completed later on the same date:** the maintainer authorized
retiring the old checkout after receiving. It has now been deleted; see
[the retirement checkpoint](forgejo_retirement_2026_11_20.md) for preservation,
temporary cleanup and post-removal checks. Historical receiving receipts retain
their original state.

**Scientific continuation — 2026-11-23:** the
[larger-system results](evidence/reference_validator_larger_systems_v1/README.md)
complete the d12 reference and the matched worker benchmark identified below
as pending at receiving.

## Operating destination and authority

Use the private [TopoMT Forgejo repository](https://git.uibcdf.org/MolI/topomt)
for internal Git and issue/PR work. Read the canonical
[MolI Git operations guide](https://git.uibcdf.org/MolI/MolI-git/src/branch/main/MOLI_GIT_GUIDE.md),
available locally at `../MolI-git/MOLI_GIT_GUIDE.md`. The consulted local guide
belongs to MolI-git revision `009a1553c99fc7b43b62eea6a185bedaeefa5b1b`.
MolI-git operates the infrastructure; component scientific ownership and
MolSysSuite governance retain their separate authorities.

- Active checkout: `/fast_data/home/liliana/repos@MolI/topomt`.
- Source checkout at receiving: `/fast_data/home/liliana/repos@uibcdf/topomt`;
  subsequently removed under the retirement checkpoint above.
- Fetch and push `origin` were checked as the Forgejo SSH destination
  `192.168.0.100:2222/MolI/topomt.git`; neither is GitHub. Check the push URL
  again before future publication.
- Internal tracker: [Forgejo issues](https://git.uibcdf.org/MolI/topomt/issues).
  Use `fj` with explicit host for daily work; automation uses the Forgejo API.
  Keep credentials outside versioned records and logs.
- GitHub remains unavailable. Do not fetch, push, query its API or attempt
  public publication/CI there. Forgejo continuation does not restore public
  deployment or inaccessible LMMV-authored records.

The earlier blanket pause on internal development is superseded by the
maintainer's current instruction. Its original evidence and historical
operating context remain readable in the dated pause checkpoint.

## Source integration

The live Forgejo fetch gave `4b4d61421d4451ce4cc5e9ceee9865104a61dc7e`.
The old local main is `7910022` and their common ancestor is `88c15de`.
Each side contains two distinct subsequent commits:

| Side | Commits retained | Meaning |
| --- | --- | --- |
| Forgejo/current checkout | `f2d99b7`, `4b4d614` | Updated synchronized MolSysSuite guide and imported issue mapping. |
| Previous local checkout | `de5d20c`, `7910022` | Validator capacity/checkpoint work and its durable raw logs, never assumed published to GitHub. |

Import uses the old checkout as a local Git object source. Integration preserves
both histories with a merge; no reset, rebase, force push or rewriting of the
old commits is selected. The only textual conflict is `devguide/README.md`;
its resolution keeps the Forgejo tracker and the recovered scientific checkpoint,
with the current receiving record as the entry point. The synchronized common
guide and existing `ISSUE_TRACKING.md` are retained byte for byte.
Local safety ref: `checkpoint/forgejo-before-local-receiving-2026-11-20`.
On 2026-12-10 the same branch name was also saved on Forgejo at the
pre-integration Forgejo tip `4b4d614`, already an ancestor of `main`.

No claim is made that Forgejo equals GitHub's current HEAD: GitHub was not
queried. The old `gh-pages` remote-tracking ref is public-documentation history,
not another unpublished development branch. Receiving left the old clone
untouched; the subsequent authorized retirement is recorded separately.

## Exact scientific continuation

The imported [larger-system evidence](evidence/reference_validator_larger_systems_v1/README.md)
and all earlier frozen evidence retain their original bytes and source scopes.
In particular, the capacity changes are exactly those already recorded:
256 atom/center rows and 131072 source constraint steps. Other precision,
facet/vertex/edge/analytic-frontier and execution limits remain unchanged.

| Additional benchmark case | Saved cell inventory | Complete independently checked reference | Matched worker benchmark |
| --- | --- | --- | --- |
| `blind_well_d8_r6` | 172/172 | One region, one free hull-boundary patch, 1012 signed pieces; total/per-region precision resolved. | Not started. |
| `blind_well_d12_r6` | 209/209 | Not started; local cell completion alone supplies no accepted global count or volume. | Not started. |

Their exact Models, original PDBs, all 25 local cell-prefix bundles and first
complete proof remain in `paused_work.zip`, with verified manifests. The eight
restart helpers remain in `execution_drivers.zip`. Use the dated checkpoint's
non-overwriting restoration recipe from this checkout; it uses repository-relative
payload paths. Do not rerun completed exclusive-output phases or overwrite old
receipts. Source-bound work still requires its recorded source/runtime; ordinary
saved-proof reading requires fresh independent checking. Migration adds no
scientific qualification, new native geometry/notebook, provider run or protein
phase. The full new 1/2/4-worker benchmark remains the selected unfinished work.

The validator's current owner is
[Forgejo #41](https://git.uibcdf.org/MolI/topomt/issues/41), mapped from historical
GitHub #76 and verified open during receiving. The import has 4 of the 43
comments reported by the source; it is not a complete recovered conversation.
Use [ISSUE_TRACKING.md](ISSUE_TRACKING.md) for other mappings and unavailable
records. Preserve original GitHub numbers in old reports, capsules and
comparative findings; new cross-repository references use full Forgejo URLs.
Native #181/#180/#184/#188, canonical #60 and broad qualification #16 keep their
historical identities and scientific scopes. An absent imported issue is not a
resolved task; recover the inaccessible records when account access returns.

## Private local assets

The [shared-data guide](shared_development_data.md) records the later transfer
of project data to the shared SSD and private material to Liliana's workspace
on that SSD. The receiving checkout retains links for the original paths.

Local research material is received outside Git under the same relative paths:
`.cache/`, `.molsyssuite/` and `.molsyssuite-tools/`. This includes raw runs,
prepared structures, notebook outputs, original-provider builds, exact nested
source checkouts and administrative SDK evidence. A saved JVM crash log outside
those roots is also retained as historical evidence. No existing differing
destination file is overwritten; any conflict preserves the old version in the
private receiving directory.

Receiving completes with **53,065 files/symlinks and 6,857,762,116 bytes**
(6.86 GB decimal), all destination bytes, modes and symlink targets verified.
There are no destination conflicts or overwritten differing files. The full
filesystem walk includes nested Git checkouts that a top-level ignored-file
listing alone would not enumerate.

| Private asset group | Files/symlinks | Bytes |
| --- | ---: | ---: |
| `.cache` research material | 52,486 | 6,841,864,012 |
| `.molsyssuite` historical SDK | 404 | 9,477,938 |
| `.molsyssuite-tools` overlays/evidence | 174 | 6,387,067 |
| Historical JVM crash log | 1 | 33,099 |

The private receipt and file/symlink SHA-256 inventory live in
`.cache/forgejo_receiving_2026_11_20/`. Research trees are preserved completely,
including bytecode inside historical integrity-test fixtures; project runtime
bytecode and regenerated tool caches outside these roots are not transplanted.
The routine mypy/pytest/Ruff caches, `docs/_build`, and old `topomt.egg-info`
are regenerated rather than treated as source or installation evidence.

Copied historical environments and SDKs are preservation inputs, not active
environments. Do not activate their old prefixes or fetch their historical
GitHub remotes. Original absolute paths inside receipts and programs retain
their provenance; adapt a copied helper explicitly for a new run instead of
rewriting frozen evidence. Shared consultation sources in `~/repos@others`
remain available on this machine without copying or pulling them.

The sole old tracked edit is generated `topomt/_version.py`, SHA-256
`d76f39e77bb54929c2d4a02f55ec04d61534ec09df776d2fe89ef731626a88b5`.
Its exact bytes and binary-capable Git patch are preserved in the private
`legacy_worktree/` receipt directory. It is not silently substituted for the
receiving checkout's generated SCM version or committed as a scientific change.
That snapshot and patch remain available after the old checkout's retirement.

Partial transfer stop receipts and logs are preserved; redundant partial
inventories were subsequently removed under the retirement checkpoint. Initial
conservative stops responded to brief PSI signals; later combined-swap stops
did not distinguish paging in from eviction. The final copier records both swap
rates separately, retains the 20%/4 GiB RAM reserve, stops on heavy swap-out,
rapid available-RAM loss or stronger memory pressure, and advises the kernel
about its own sequential per-file cache use in 8 MiB windows. It uses one CPU,
niceness 10, low I/O priority, 16 MiB/s copying and 32 MiB/s verification, a
1 GiB address-space limit and finite CPU/wall budgets. These transfer controls
do not alter the independent scientific checker or historical benchmark limits.
The final resumed copy/readback pass takes 373.312 s with 90,196 KiB peak RSS;
that is not the total cost of the earlier partial attempts or a scaling result.
Observed headroom is not a reservation or a zero-impact guarantee.

## Development environment

The selected environment is `MolI_dev@3.14`. The tools' login shell initially
still resolves the older environment, so use the new prefix explicitly or
activate it before running commands:

```bash
conda activate MolI_dev@3.14
python -c "import sys; print(sys.executable)"
```

The new interpreter reports Python 3.14.10, with the same full runtime identity
as the paused source-cell workflow. This is not by itself execution qualification.
Receiving checks use the new interpreter and verify installation outside the
checkout; importing from the repository working directory alone is insufficient.
Initial isolated inspection found no TopoMT installation and found `numba`
and `mypy` absent. The maintainer supplied Numba 0.68.1 and mypy 2.4.1.
TopoMT was then installed editable from this checkout with `--no-index`,
`--no-deps` and `--no-build-isolation`. An isolated `python -I` import outside
source-path discovery verifies the new checkout, editable metadata, matching
runtime/installed version and an empty public `Topography`. `pip check` passes.
The editable build regenerates the receiving checkout's `topomt/_version.py`;
that local generated delta stays outside the integration commit. The old
checkout's separate version edit remains preserved in its snapshot and patch.
The editable build uses the installed development backend; this is not an
isolated-build, public distribution or complete environment-matrix qualification.

The fresh import also emits a pre-existing `SyntaxWarning` in
`topomt/_private/atom_label.py:11` about an invalid escape in a regex literal. The module
is unchanged from the source baseline; the observation is retained in the
private import log. It does not prevent importing or the selected public tests.
This migration does not modify that unrelated expression.

Mypy initially could not locate the editable PyUnitWizard package during static
checking. Pointing `MYPYPATH` to its actual runtime source root resolves the
lookup; all 51 reference-validator modules then pass. Reproduce that receiving
configuration from this checkout with the new environment active:

```bash
MYPYPATH=/fast_data/home/liliana/repos@MolI/pyunitwizard \
  python -m mypy --config-file devtools/mypy_reference_validator.ini
```

The existing local lifecycle-index renderer still builds historical GitHub
links from legacy report keys. Keep those keys and original numbers intact;
use the mapping and full Forgejo URLs for current work. Shared reporting/guide
adoption is owned by
[MolSysSuite #108](https://git.uibcdf.org/MolI/MolSysSuite/issues/108) and its
[PR #109](https://git.uibcdf.org/MolI/MolSysSuite/pulls/109), referenced by the
consulted MolI-git guidance. This receiving does not rewrite frozen reports or
claim that every historical GitHub-specific administrative tool has migrated.

## Receiving disposition

**Completed at local source/environment scope.** Both old local commits and
both Forgejo-side commits are retained. Private assets, the original tracked
edit and frozen scientific inputs are preserved. Selected receiving checks
pass in `MolI_dev@3.14`:

- 97 validator capacity/power-cell/hull/Model/reporting tests.
- Four public native controls: the frozen tetrahedron at nm/pm policies,
  changed-input rejection and empty `Topography`.
- Ruff check/format on the selected 53 files and mypy on 51 validator modules.
- Report-index and offline comparative consistency, artifact/source hashes and
  new/updated local Markdown file targets.
- Isolated editable import and clean `pip check`.

The [versioned receiving summary](evidence/forgejo_receiving_2026_11_20.json)
records the exact scope and private-receipt fingerprints. Raw logs, resource
records, transfer manifests and receiving helpers remain in the ignored private
receiving directory. The merge uses the ordinary non-force route to Forgejo;
exact remote-head readback is retained locally after publication. There is no
GitHub access, public deployment or new remote-CI qualification in this work.
Receiving left the source checkout unchanged. Its subsequent authorized removal
and fresh continuity checks are recorded in the retirement checkpoint above.

Resume the selected larger-system work with the archived inputs and helpers:
first independently admit/check the complete d12 reference, then freeze the
matched 1/2/4-worker protocol and run its bounded comparisons. The new benchmark,
broader native admission, full suite, public/installed matrix and original
provider requalification remain separate work under the retained owner scopes.
