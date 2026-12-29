---
summary: Track TopoMT Python matrix evidence before a support or release claim.
issue: uibcdf/topomt#16
status: partial
opened: 2026-09-08
closed:
verification: measured
area: [governance, ci]
guard:
normative:
blocked_by: []
supersedes: []
---

# Track Python matrix evidence

## What

The original Python 3.11–3.13 policy wiring has been implemented. TopoMT
remains incubating, and its full test matrix is not passing evidence for a
support or release claim. This open record tracks that distinction without
requiring scientific test failures to be fixed during governance work.

## How

At source `015cb48001e947301b6eb42e8174d17aa7acb1b2`, package metadata
declares `>=3.11,<3.14` and Ruff targets `py311`. The policy workflow calls
`check-python-repository.yaml@policy-v1.5.2`. The Ruff workflow runs full
`ruff check .` and `ruff format --check .`. CI configures Python 3.11–3.13,
pins Pytest Receptor `0.6.0`, selects `--receptor=ci`, and installs controlled
suite source revisions including ArgDigest and MolSysMT.

Policy run `36311638223` and Ruff run `36311638009` passed at that source.
CI run `36311638015` failed all six test jobs with
`ModuleNotFoundError: alphaspace2`; GH Run Receptor `1.0.0` reported the
failure. That work belongs to TopoMT's component developers. It remains
visible as an unmet matrix gate before any support or release claim.

## Why

The old issue description still lists missing ArgDigest setup, Ruff cleanup,
and an older reusable workflow revision as current work. Those descriptions
are stale. Keeping only the actual matrix-evidence gate avoids conflating
governance configuration with early scientific implementation.

## What was refuted

Current configuration and successful policy/Ruff runs refute the old claim
that the shared workflow or complete Ruff gates are absent. The failed matrix
does not establish a passing Python support claim.

## Scope and exclusions

This record tracks support and release evidence only. Ecosystem library/tool
adoption is under `uibcdf/topomt#56`; reporting governance is under
`uibcdf/topomt#54`. Scientific fixes remain with the TopoMT team.

## Acceptance criteria

Before a release or unqualified supported-matrix claim, demonstrate passing
installed-package and test evidence for the claimed Python and OS cells under
the current MolSysSuite CI policy, or record an explicit bounded policy
decision where that policy permits one. Do not mark a failing matrix as green.

## Clean source and generated versions on 27 December 2026

Reproduced [BindingMT's observation](https://git.uibcdf.org/MolI/topomt/issues/74#issuecomment-17631)
on a later clean detached checkout, `ae11f54be2fd3812c9bac1ac566034da39558c56`.
Git described it as `0.5.0-1244-gae11f54b`. The tracked version still
carried an older dirty suffix. Confirmed the imported module belonged
to the disposable checkout before and after metadata generation.

| Source of identity | Value |
| --- | --- |
| Clean source `topomt.__version__` | `0.5.0+590.g8567b85.dirty` |
| Shared `importlib.metadata.version('topomt')` | `0.5.0+581.gf36d4bc.dirty` |
| `versioningit.get_version(project_dir='.', fallback=False)` before generation | `0.5.0+1244.gae11f54b` |
| Fresh module and newly prepared editable metadata | `0.5.0+1244.gae11f54b` |

Used Linux, Python 3.14 in `MolI_dev@3.14`, setuptools 84.2.1, and only
the declared versioningit 2.3.0 package and its metadata from `topomt-dev`
on the temporary build path. The shared environment has versioningit 3.3.0.
Ran `setuptools.build_meta.prepare_metadata_for_build_editable` with an
empty output directory outside the clone. Read that directory's
`.dist-info` explicitly. The only tracked change was `topomt/_version.py`.
No installation or change to the active clone was needed.

Retain these checks for the packaging review under [#74](https://git.uibcdf.org/MolI/topomt/issues/74).
The existing metadata can identify a different build from the imported
source. Keep the tested SHA with the measured result. Recheck a wheel
and sdist from clean sources before qualifying a release.

## 2026-10-01 notebook dependency regression

CI `36874210900`, at `3da03db196c3a679af54152a868024eae187aada`, failed all
six matrix jobs during collection: the new tetrahedron reference test imports
`QuantityRecord`, which was absent from the controlled PyUnitWizard revision
`342babd`. Local validation imported a newer editable revision, so it did not
expose that mismatch. GH Run Receptor identified the failed jobs; native failed
logs established the exact import error. This is a regression introduced by
the notebook tests, not a native DFND calculation failure.

The controlled source pin is advanced to the canonical QuantityRecord feature
commit `23554a7aca31cba144ef248b9771d4668815dd1c`. Its PyUnitWizard source matches
the locally tested checkout; its codec is provisional. The adopted reference
tests exercise record decoding and dimensional quantities without adding a
TopoMT-specific serialization fallback. A passing full matrix remains a separate
gate; the pin correction alone does not establish it.

## 2026-10-01 subsequent matrix evidence

CI run `36887103616` at `88e2164c17b118327ff8fc7383a9b2a4c1e60ed0`
failed. GH Run Receptor reported five cells failing Conda environment setup;
bounded failed-log inspection identified `ENOENT` in setup-micromamba's shell
setup. The macOS/Python 3.11 cell reached pytest and failed
`tests/test_dfnd_morphometrics.py::test_funnel_motif_detects_steady_narrowing`.
These failures are distinct from the corrected QuantityRecord collection error
and from the separately passing local CAST regressions. The full matrix remains
an unmet support gate; no CI or DFND fix is included in the bounded CASTp slice.

## 2026-10-01 b564a85 job evidence

In CI run `36922512390`, the completed Ubuntu/Python 3.13 job `110571755495`
reports seven failures, 984 passes, 85 skips and five expected failures.
GH Run Receptor identified failing test jobs; the native job-log API supplied
the bounded pytest causes while other matrix cells were still running:

- four DFND raw-characterization hash comparisons;
- two fpocket native/wrapper comparisons invoking an unavailable executable;
- the dependency-contract test finding `depdigest` absent from installed metadata.

None of those named failures is in the CASTp selectors. This completed job
does not certify the other cells or a green matrix. The new CASTp radius-profile
slice has separate local evidence; the wider failures remain outside that slice.

## 2026-10-01 9516716 job evidence

In run `36937886645`, the completed Ubuntu/Python 3.13 job `110622317159`
reports seven failures, 1,590 passes, 85 skips and five expected failures.
GH Run Receptor identified failed test jobs; its pending-run report did not
resolve their causes. Native failed-log inspection was unavailable while the
run was active, so the completed job-log API supplied the bounded causes.
They are the same four DFND raw hash comparisons, two unavailable fpocket
executable comparisons and missing `depdigest` installed metadata described
above. No CASTp selector failure is reported. This is evidence for that
completed cell only; the other cells and subsequent source remain uncertified.

## 2026-10-02 completed 387f9b4 matrix evidence

Run `36942562766` completed with all six test cells failing. GH Run Receptor
named dependency metadata and DFND morphometrics failures; its bounded causes
did not describe every failure. Native failed logs establish additional
CASTp connectivity failures in both Ubuntu and macOS Python 3.11/3.12: seventy-two
modern-void setup errors and six geometry-policy failures reach per-atom
`n_bonds`, then NumPy's inconsistent empty-array dimensionality. The Python
3.13 cells instead reach the CASTp tests without that error; Ubuntu reports
1,968 passes and seven wider failures, macOS 1,967 passes and eight failures.

MolSysMT's owning issue `uibcdf/molsysmt#283` is already closed with source
fix `91f157eeb`. TopoMT CI still installs `3bcfaf4`, which predates that fix.
Adopting and validating the corrected controlled provider source is consumer
work here; no downstream bond-query implementation or silent fallback is
appropriate. The local forty-system feature audit uses the working Python
3.13 development environment and does not establish matrix compatibility.
The other failures (DFND, fpocket, dependency metadata and additional older-cell
scientific checks) remain part of this support gate. No passing matrix is claimed.


## Required four-minor adoption — 2026-10-03


## What

The suite maintainer requires Python 3.11–3.14 from every Python member under
uibcdf/molsyssuite#51 and immutable `policy-v1.5.3`. Inspected source `b1969bcc04468ab6e4899062a91a00450458bdb8`
still excluded 3.14. This record separates required adoption from scientific
qualification and public delivery.

## How

Metadata, contributor instructions, required full CI, applicable recipe and
installed-candidate matrices now cover `>=3.11,<3.15`. Routine development
stays on 3.13. Recovery requires successful **executed** Linux full tests on
all four minors before advancing its watermark. PR/internal-push schedules
and all existing scientific assertions/test selection are preserved.

The new 3.14 lane uses the existing controlled-source mechanism, with MolSysMT
`3eb5afd1de087f775b78d7fa45ad69cca3a02d43` and MolSysViewer `ec4c71e574d798b7c8675b7e7e983da878ce9889` (metadata inspected to admit 3.14;
the suite transition records their qualified source pair). Older minors keep
their prior source revisions. Where needed, the 3.14 environment keeps the
3.13 scientific dependency surface and uses published Pytest Receptor 1.1.0.
These source routes remain test evidence, not publicly delivered closure;
replace them after reviewed compatible public packages are independently
installed. Do not bypass Requires-Python.

## Why

Old provider revisions cap Python below 3.14, so changing only the consumer
bound would leave ordinary installation blocked. A three-minor matrix must
not clear the new required four-minor CI debt.

## What is measured and what is assumed

Source metadata, exact provider bounds, existing CI and prior recipe/resource
gates have been inspected. New solver, installation and full-test outcomes
are recorded as obtained; configuration alone proves none of them.

## Alternatives and refuted paths

Metadata overrides and tolerated/skipped scientific failures cannot establish
support. Replacing older-minor dependency generations globally would expand
the compatibility surface unnecessarily; the new route is scoped to 3.14.

## Scope and exclusions

Governance and ecosystem compatibility only. Scientific defects remain with
the owning component team and are neither suppressed nor fixed here. Source
configuration does not authorize public upload or a delivered-support badge.

## Acceptance criteria

- Coherent four-minor metadata/recipe/full-CI/installed-artifact contract.
- Ordinary installed 3.14 import and full relevant tests, or concrete owned
  blockers that preserve actual failure and bounded pending adoption.
- Historical three-minor evidence cannot clear skipped-CI debt.
- Candidate/channel and fresh public clean-install evidence precede admission.

The recovery regression is
`tests/test_ci_backlog.py::test_a_previous_three_minor_matrix_cannot_clear_314_debt`.

### Test-results publisher condition inspected on 2026-10-03

Expanding the matrix exposed an existing malformed mixed expression in the
test-results upload condition. Actionlint reported that surrounding text made the
condition always true. The complete condition is now one GitHub expression,
retaining test-results publication only from Linux/Python 3.13 after failed tests
as well as successful tests, unless the run is cancelled. Python 3.14 cells
run the suite without publishing additional test-results uploads. The separate
coverage report publisher was already correctly scoped to Linux/Python 3.13.

### First Python 3.14 execution and packaging guard — 2026-10-03

Source `e1d2fee16f1666e8c2b673b229243d8bf422eae0`, CI
[37105640084](https://github.com/uibcdf/topomt/actions/runs/37105640084),
passed reporting governance, ordinary installation, off-checkout import and
interpreter/architecture checks on both Python 3.14 platforms. Linux executed
the full suite: 2,003 passed, seven failed, 85 skipped, five xfailed in
2,081.73 seconds. The older cells remain unqualified until their final results.

One failure is a packaging guard defect: it compares bare dependency names
with complete requirement strings and rejects the already required
`depdigest>=0.12.0`. The guard now uses the existing public
`packaging.requirements.Requirement` parser to obtain dependency names. It
retains all required providers and optional-feature assertions; its focused
local test passes. This does not change runtime dependencies or scientific code.

The other six Linux 3.14 failures are four DFND characterization hash
mismatches and two fpocket parity failures (missing `fpocket` executable,
with a nested `ImportError` keyword-argument error). They remain component
team work under this matrix-evidence issue. No scientific expectation, skip,
engine availability or numerical implementation is altered. This source is
not a passing scientific matrix or public 3.14 admission.

## Routine policy 1.5.4 adoption — 2026-10-03

The maintainer authorized publication and adoption of policy-v1.5.4 under
uibcdf/molsyssuite#39. The immutable tag points to central e459ea0; the
component now calls that published gate and receives the byte-identical
canonical guide through the suite synchronizer. Routine development uses
Python 3.14. The existing full Python 3.11–3.14 matrices and skipped-commit
recovery semantics are preserved; no public package is published here.
Local conformance and changed-workflow Actionlint checks pass. Hosted
policy and applicable routine checks are dispatched separately from skipped
direct pushes; their exact commits and outcomes remain to be measured.

The independent reporting/governance interpreter moves to 3.14. Complete
scientific matrices already contain 3.14; coverage-only publication retains
its existing measured 3.13 lane. A configured development environment is
not fresh installed-artifact or public-channel qualification. Scientific
failures and remaining distribution gates remain owned by their existing issues.


## Wide-tube receiving scope — 2026-11-11

The #183 source study has 65 passing selected tests and five explicit strict
pending scientific targets under #180/#181/#184; full suite/GUI/installed/matrix
qualification is not inferred. See `devguide/evidence/wide_tube_local_validation_v1.json`
and `wide_tube_portable_v1.json`. The #185 encoder fix at 3ad9515 preserves
bibliographic strings in new captures; the first wide attempt remains historical
and is not accepted for portable attribution. Audit/reconstruct older saved
bibliographic metadata from original identities/offline declarations before
qualifying it, preserving frozen bytes. Startup Pint-cache and pre-existing
atom-label SyntaxWarnings remain visible; clean-source module identity and
actual producer version are recorded separately. This issue retains that broader
source/delivery qualification; #185 closes only its bounded serializer correction.
