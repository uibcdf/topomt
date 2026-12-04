# TopoMT

## Mandatory MolSysSuite instructions

Read and follow `MOLSYSSUITE_GUIDE.md` before working in this repository.

Within their stated scope, its common rules take precedence over this file
and any nested `AGENTS.md`. Local instructions may refine them; deviations
require the documented policy exception process.

The synchronized guide is owned by `uibcdf/molsyssuite`. It includes the
[reusable-tool ownership rules](MOLSYSSUITE_GUIDE.md#modular-reusable-tools)
and [working-instruction rules](MOLSYSSUITE_GUIDE.md#durable-working-instructions).
For work under `devguide/`, also read `devguide/AGENTS.md` and its local
reporting protocol. Keep repository-specific instructions below.

## Forgejo working direction — 2026-11-20

The maintainer resumed internal development in `~/repos@MolI/topomt`, with
Forgejo as `origin` and the development environment `MolI_dev@3.14`.
Read [the receiving checkpoint](devguide/forgejo_receiving_2026_11_20.md),
[issue tracking](devguide/ISSUE_TRACKING.md) and the canonical
[MolI Git operations guide](https://git.uibcdf.org/MolI/MolI-git/src/branch/main/MOLI_GIT_GUIDE.md)
(local source: `../MolI-git/MOLI_GIT_GUIDE.md`). Check the push destination before
publishing and push only to Forgejo. Do not contact GitHub until the maintainer
lifts its account-related restriction. The earlier blanket pause is superseded
for this internal workflow. Use Forgejo for internal work and preserve original
GitHub issue numbers, frozen evidence and historical references; use
`devguide/ISSUE_TRACKING.md` to resolve their mapped counterparts.
The former `~/repos@uibcdf/topomt` checkout has been removed after verified
receiving; see [the retirement checkpoint](devguide/forgejo_retirement_2026_11_20.md).

## Local working context

*A Python library for the hierarchical analysis of molecular surface topography.*

Upstream source checkouts are available in `~/repos@others` for consultation.
Use them when reviewing external implementations; inspect their exact revision
and local changes before using or updating a checkout as a reference. The local
inventory is described in `devguide/engine_references.md`.

### Development checkout and shared data on Ixtlilton

Keep source, documentation, notebooks, fixtures and other work intended for
version control in the checkout. Use `main` or a temporary Forgejo branch as
appropriate. Store retained unversioned data needed by developers under
`/fast_data_2/MolI/topomt/local_data/` with access for `moli-users`. Record the
shared path and data identity in the owning study or development record. Use
the existing compatibility links for workflows that refer to `.cache/`.
Keep per-user state and restricted provider installs in the private
`/fast_data_2/users/<account>/` area. Follow
[the shared data guide](devguide/shared_development_data.md) for placement and
access.

### Temporary development resources

Follow the [development resource lifecycle](devguide/development_resource_lifecycle.md)
for caches, task directories, builds and auxiliary environments. Prefer the
existing development environment and managed scratch. Regenerable, disposable
work files may live at ignored paths in the checkout while useful to that
clone. At task closeout verify retirement of disposable resources, and record
the owner, continued use and next review for resources kept beyond the task.

### DFND development

DFND working direction (2026-11-07): develop the native method one synthetic
case at a time, guided by its independently justified geometry and observed
behaviour. Freeze inputs/references, inspect raw and public results, and make
focused, test-first changes supported by the case before moving on. Continue
through the synthetic phase before starting new protein-characterization work.
Use `devguide/DFND/notebook_laboratory_checkpoint.md` for the active sequence;
catalog labels and agreement with other engines are not independent truth.

DFND priority refinement (2026-11-08): remain with `regular_tetrahedron`,
`closed_shell` and `shell_with_opening` before adding another geometry. Audit
the complete route into `Topography`, including catalog refinement, public
relations and recoverable supports, and resolve the open scientific questions
for these inputs with explicit evidence. Keep unresolved outcomes and their
owning issues visible; passing the initial controls is not the completion rule.

DFND continuation (2026-11-10): after the completed finite three-case checkpoint,
the maintainer selects `straight_tube_narrow_dense` under #178. Its independent references
and initial source observations expose physical-boundary budget #180 and
all-atom/public-candidate qualification #181; general paths remain #76. Stay
with this tube before another geometry. Use the current laboratory checkpoint
and preserve all earlier frozen case evidence and source-scoped resolutions.

DFND companion delivery (2026-11-11): the maintainer-selected BenchLab unit for
`straight_tube_wide_sparse` is established under #183, with independent references,
actual public receiving, executed readers and a verified hosted download. See
`devguide/archive/benchlab_wide_straight_tube.md`. Preserve both tube inputs and
their original evidence. Scientific follow-up remains physical budget #180,
local/all-atom qualification #181, wide numerical boundary ambiguity #184 and
wider paths #76. The wide 1.4 Å positive profile does not qualify the narrow
input or start another geometry family, original-provider run or protein phase.

DFND continuation (2026-11-11): the maintainer-selected `dumbbell` BenchLab
unit is delivered under #186, including independent named-anchor references,
actual native/public hierarchy receiving, executed readers and verified hosted
download. See `devguide/archive/benchlab_dumbbell.md`. The next selected phase
is the joint six-case review #187. Retain physical availability #180/#184,
the older tube #181 profiles, five-domain diagnosis #188 and broader #76/#60/#16.
Do not impose monotone component counts: shrinking physical free sets can
fragment. Preserve earlier source/evidence scopes and all prior artifacts;
new unit delivery does not resolve those scientific questions or select another
geometry, original provider/server run or protein phase.

DFND review checkpoint (2026-11-12): the bounded six-case disposition under
#187 receives 19 actual public profiles and preserves original case evidence.
Use `docs/content/benchlab/synthetic/six_case_review.md` and the current laboratory
checkpoint. Next address #181's physical public qualification, retaining local
operators/supports and the distinction between point checks and complete
carrier/path proofs. Boundary #180/#184, five-domain diagnosis #188 and broader
#60/#76/#16 retain their scopes; this review selects no new geometry or protein.

Independent reference-validator priority (2026-11-12): correctness, justified
exact geometric/topological decisions and certified numerical precision take
precedence over runtime. Matching or beating DFND or third-party execution
speed is not an acceptance criterion. Accept costlier calculations; optimize
only while preserving the justified guarantees. Follow
`devguide/DFND/physical_reference_validator_plan.md` and the detailed stages in
`devguide/DFND/physical_reference_validator_implementation.md` under #76, with
#181 as first consumer. Start with P0/P1 model/checker and construction
feasibility; neither a plan nor a volume-only prototype qualifies the complete
validator. The first P0 source/checker tranche and remaining work are recorded in
`devguide/DFND/reference_validator_checkpoint.md`; selected exact certificates do
not qualify general region enumeration or requested precision. Comparative
precision/exactness claims still require evidence.

DFND method documentation lives in `docs/content/dfnd/`. Changes to operators,
query policies, catalog promotion, units or physical interpretation must review
the corresponding chapters, derivations and worked example in the same delivery.
When accelerating the strict DFN, keep every full-dimensional dry tetrahedron
in the dry graph with its source atoms, face neighbors and boundary evidence.
Solid-side relief and convexity studies need these records. Verify the dry
graph as well as the accessible regions when testing an optimization.
Use `devguide/DFND/documentation_checkpoint.md` for the source/evidence map and
the executable example guard. Keep mathematical reference objects, implemented
approximations and tested observations distinct. Reconcile corrected limitations
through the comparative-finding workflow below; dated examples remain historical
evidence, not an independent current limitation list.

Immediate priority (2026-11-07): consolidate the original providers and add four
or five no-cost third-party engines before further BenchLab development. Follow
`devguide/external_provider_expansion_plan.md` under #135. Preserve distinct
cavity, channel and predicted-site semantics and require original-execution
evidence before claiming an engine works; resume the native synthetic sequence
after this batch.
The bounded source batch is completed in
`devguide/original_provider_expansion_checkpoint.md`; resume the native
synthetic sequence while keeping installed/public qualification separate.

MOLE continuation (2026-11-08): the maintainer selected original local MOLE as
the next provider under #140 and installed .NET SDK 10. Keep the original
maintained Webchemistry source and legacy MOLE tree distinct. Follow
`devguide/mole/overview.md` and its source checkpoint; preserve original
profile/cavity definitions and scientific code. This integration's molecular
smoke controls do not start native DFND protein characterization.

Study-area direction (2026-11-07): use descriptive case names without numbering.
Maintain one versioned study unit per system, including independent references,
DFND observations and original third-party comparisons. Prepare the same case
content for documentation integration and a future standalone study/benchmark
site. Canonical public sources live in `docs/content/benchlab/`, with separate
`synthetic/` and `molecular/` collections and one descriptive directory per case.
See `devguide/DFND/study_zone.md` for the working design and its limits.
Review and edit the BenchLab notebooks in place. Use Git to inspect earlier
versions. Check the current notebooks against the relevant scientific inputs
and references.

Discussions maintenance: before creating, reorganizing or triaging resource
conversations, read `devguide/discussions.md` and consult
`devguide/discussion_resources.md`. Reuse the canonical resource thread,
classify it by resource type and supported feature/context labels, and link
relevant study records and actionable issues in both directions. Preserve thread
history and distinguish documentary study, executed comparisons and integration.
Every concrete future action in any Discussion, including pending assessment,
needs an owning issue linked from its originating post/comment. The issue board
owns scheduling and disposition. Before finishing upkeep, inspect new/revised
posts and replies for untracked actions, reuse/create the owning issues and keep
the current follow-up coherent when work closes. Use the dated coverage map in
`devguide/discussion_actions.md`; a closed organization issue does not cover a
new resource review. Pure informational material must not hide promised work.

Comparative findings: before recording an advantage/limitation, changing behavior
linked to one, closing its issue or writing a scientific claim, read
`devguide/comparative_findings.md`. Reconcile the current card, hub, lifecycle
register, method/case summaries and owning issue/report in the same delivery.
Preserve historical evidence; mark incomplete reconciliation `needs_review`.
Run the comparative-finding and report-index checks. A corrected source-scoped
limitation cannot remain in the current view or be reused as a present-day paper
claim without target-specific review; issue closure alone does not prove a fix.

---

## External Tooling Guides (Required for Development)

These guides are required reading for anyone developing this library. They describe how
external tools must be used here.

- `GH_RUN_RECEPTOR_GUIDE.md` — Required guide for compact, truth-preserving inspection of
  GitHub Actions runs and the native-command fallback.
- `ACKREDIT_GUIDE.md` — Required guide for optional scientific attribution and citation
  reporting.

For new or changed scientific methods and third-party routes, also follow
`devguide/attribution.md`: verify offline bibliography, credit the reached
completion boundary, preserve original result versions/references, and test
selected branches, reuse, optional failure and saved reading with real Ackredit.
Native adaptation must not be recorded as execution of the original software.

## 1. Purpose of This File

This file defines how automated agents and human contributors must work with the **TopoMT** repository.  
It serves as a guide for consistent, transparent, and safe collaboration between humans and automated systems.

All contributors must also read `MOLSYSSUITE_GUIDE.md`. It is the synchronized,
read-only suite-governance guide owned by `uibcdf/molsyssuite`; shared policies and
cross-component improvements are reported there as the guide directs.

Before filing or closing a defect or proposal, read
`devguide/reporting_protocol.md`. Open the owning GitHub issue first, create
the record from `devguide/templates/report.md`, and regenerate the queue
indexes with `python devtools/devguide_index.py`. Run
`python devtools/devguide_index.py --check` and
`python -m pytest tests/test_reporting_protocol.py` before committing a
report lifecycle change. Archive resolved records; never delete them.

---

## 2. Project Overview

**TopoMT** is a Python library designed for the hierarchical analysis of molecular
surface topography. It provides a unified framework to identify, classify, and
relate topographical features such as concavities, convexities, interfaces, and
boundaries across biomolecular surfaces. By representing these features through
a structured hierarchy — from local shape elements to higher-order surface
regions — TopoMT enables researchers to quantify molecular geometry, compare
surface architectures, and integrate shape-derived information into
structure-based modeling, drug-design, and biophysical analysis workflows. The
library is developed as part of the MolSysMT ecosystem, ensuring smooth
interoperability with molecular systems, trajectories, and other computational
toolkits for molecular science.

Design principles:

- **Composability:** small, reusable components.
- **Extensibility:** easy to add new feature types or surface descriptors.
- **Robustness:** strict type checking and dimensional consistency.
- **Measured performance:** pursue real workflows that run quickly and use memory
  efficiently. Base performance claims and optimizations on representative
  measurements
  while preserving scientific correctness and failure diagnostics.
- **Accessible public API:** make routine tasks intuitive with consistent terms,
  predictable defaults and concise examples. Provide a complete, documented and
  composable public API for users who need explicit control and deeper inspection.
- **Deliberate quality:** prefer solid, reviewable increments over delivery speed.
  Take the time needed for sound scientific behavior, robust edge cases and a
  maintainable architecture, including additional iterations when needed.

---

## 3. Repository Structure

Main directories and files:

| Path | Description |
|------|--------------|
| `topomt/` | Core source code. |
| `tests/` | Unit and integration tests. |
| `devtools/` | Environment, build, and maintenance tools. |
| `docs/` | Documentation sources (Sphinx). |
| `sandbox/` | Experimental code and notes. |
| `logos/` | Branding assets. |
| `CODE_OF_CONDUCT.md` | Community standards. |
| `AGENTS.md` | Agent interaction rules (this file). |
| `README.md` | Quick start and overview. |
| `LICENSE` | License information. |
| `MANIFEST.in` | Packaging manifest file. |
| `pyproject.toml` | Build system configuration. |
| `pytest.ini` | Pytest configuration. |
| `setup.cfg` | Setup tools configuration. |

Additional `AGENTS.md` files may exist in submodules with specialized instructions.

### 3.1 Dependencies

Use current `pyproject.toml`, Conda recipe and environment files for the actual
runtime/tool classifications. MolSysMT owns molecular representation and
interoperability, and PyUnitWizard owns quantity conversion. Do not infer a
runtime dependency from a developer/docs visualization or test tool.

### 3.2 Python Versions supported

TopoMT must adopt **Python 3.11, 3.12, 3.13 and 3.14**. Routine development
uses Python 3.14. Qualification remains tracked before an unqualified support claim.

---

## 4. Coding Guidelines

### 4.1 General Conventions

- Keep PRs small and focused.  
- Use English for all code, comments, PRs, issues, and docs.  
- Use `import topomt as tpm` when aliasing TopoMT in new or revised code and examples.
- Always include or update tests and documentation for user-visible changes.  
- Follow existing patterns and maintain readability.  
- Avoid unnecessary cleverness — clarity first.
- Use the last coding standards for scientific Python projects/libraries.

### 4.2 Code Style

- Follow **PEP 8**.  
- Tools: `ruff format` (formatting), `ruff check` (linting/import sorting), `mypy` (type checking).  
- Prefer short, modular functions.  
- Use explicit, descriptive names.  
- Run applicable linting and local type checks for executable/code changes
  before committing; select documentation/governance checks for prose changes.

### 4.3 Naming

| Element | Convention | Example |
|----------|-------------|---------|
| Variables / functions | `snake_case` | `convert_units()` |
| Classes | `PascalCase` | `UnitSystem` |
| Private members | Prefix with `_` | `_parse_symbol()` |
| Boolean-returning | Suffix `_is` / `_has` | `is_valid()`, `has_units()` |

### 4.4 Docstrings

- Use **NumPy style**.  
- Each public symbol must include **Parameters**, **Returns**, **Raises**, and **Examples** when applicable.

### 4.5 Type Annotations

- Annotate all public functions (PEP 484).  
- Use `Optional[T]` for nullable types.  
- Use `Literal` or `Enum` for restricted values.  

### 4.6 Comments

- Explain *why*, not just *what*.  
- Keep comments up to date.  
- Prefer brief, focused notes.  
- Tags: `TODO`, `FIXME`, `NOTE`, `WARNING` (with author/date if long-term).

### 4.7 Error Handling

- Use custom exceptions in `exceptions.py` for domain-specific errors.  
- Never use bare `except:` clauses.  
- Provide clear and informative error messages.

### 4.8 Logging and Warnings

- Use `logging` for runtime messages.  
- Use `_private/warnings` for non-critical issues or deprecations.

### 4.9 Security and Dependencies

- Declare dependency additions in the package metadata and the appropriate
  `devtools/conda-envs/` inputs. Routine shared-workspace use follows the common
  eligibility/receiving route; a member YAML is not a mandatory separate daily environment.
- Avoid deprecated or unmaintained packages.  
- Regularly verify that dependencies are **available, necessary, and pertinent**.  
- Check dependencies periodically using tools such as `safety` or `bandit`.  
- Never commit secrets, credentials, or environment variables.  
- Avoid hardcoding sensitive information in code or logs.  
- Do not report or share secrets, credentials, or environment variables in **issues**, **PRs**, or any communication channel.  

### 4.10 String and Quotation Style

Follow these conventions for quotation marks and string formatting.

- Use **single quotes (`'`)** for strings by default.
- Use **double quotes (`"`)** only when the string itself contains an apostrophe.
- Use **triple double quotes (`"""`)** for **docstrings**, both for modules and functions.
- Use double quotes (") when the string itself contains a single quote/apostrophe 
or when double quotes make the string clearer to read. Readability beats blind
consistency.
- When a string already uses double quotes inside, you can define it with single quotes outside.
- When embedding JSON or other data formats that require double quotes by specification, preserve their native quoting style.

### 4.11  Type hints and annotations

- All source code targets **Python ≥3.11**.
- Do **not** use `from __future__ import annotations`.  
  Keep this local annotation convention compatible with every supported minor;
  test interpreter-dependent behavior where it matters.
- Do **not** wrap types in quotes (e.g., use `str`, not `'str'`), except for
  forward references to classes defined later in the file or imported under
  `if TYPE_CHECKING:`.
- Prefer explicit type annotations in all public functions and methods.
- Use concrete types (`Path`, `str`, `list[Feature]`, etc.) instead of overly
  generic ones unless generic typing is required.
- Avoid `TypeAlias` and `Protocol` unless strictly necessary for structural typing.

---

## 5. Testing Guidelines

- All public functions and modules must have tests under `tests/`.  
- Use `pytest` for test execution.  
- Run `pytest tests/` before each PR.  
- Test both success and failure cases.  
- Prefer **unit tests** for small functions and **integration tests** for workflows.  
- Keep tests independent and reproducible.  

### 5.1 Test-First Development Mode

- **For new features:** write or update unit tests first, then implement the feature until all tests pass (“code to green”).  
- **For regressions:** add a failing test that reproduces the bug, then fix it.  
- **For UI or state-based modules:** prefer component tests that validate observable changes.  

---

## 6. Documentation Guidelines

- Written in Markdown or MyST (for Sphinx).  
- Each public module must include examples and docstrings.  
- Update documentation after API or behavior changes.  
- Validate generated docs before merging (`make html`).  
- Do not include private or experimental code in public docs.

## 6.1 Docstring Style

- Always use **PEP 257-compliant** docstrings (`"""Triple double quotes"""`).
- Write the first line as a concise summary, followed by a blank line, then a more detailed description if needed.

---

## 7. Version Control and Contributions

### 7.1 Commit Messages

Use the conventional format:

```
<type>(<scope>): <short description>
```

Examples:
- `feat(core): add converter for astropy units`
- `fix(tests): correct numpy array comparison`
- `docs(readme): improve quick-start example`

Keep commits atomic, small, and meaningful.

### 7.2 Pull Requests

- Run all tests before submitting.  
- Ensure lint/type checks pass.  
- Keep PRs under 300 lines of diff when possible.  
- Include context and motivation in the PR body.  
- Link related issues with `Fixes #<id>` or `Closes #<id>`.  

Checklist:
- ✅ All tests and checks pass.  
- ✅ Code reviewed or self-reviewed.  
- ✅ Docs updated if behavior changed.  
- ✅ No debug or leftover code.  

---

## 8. AI Agent Guidelines

These rules apply to automated agents (GitHub Actions, Copilot Agents, CI bots, etc.) collaborating on this repository.

### 8.1 General Behavior

- Always wait for terminal commands to complete before proceeding.  
- Do not modify code outside the assigned scope.  
- Ask for clarification or open a draft PR if unsure.  
- Never overwrite human work or documentation without explicit approval.  
- When stuck, **ask a clarifying question**, propose a short plan, or open a draft PR with notes — do not push large speculative changes without confirmation.  
- If the repository already contains a file with the target pattern, agents should follow that pattern without asking.

### 8.2 Citation Format

When referencing files or terminal outputs in responses, use the following citation style:

1. **File citations:** `【F:<path>†L<start>-L<end>】`  
2. **Terminal citations:** `【<chunk_id>†L<start>-L<end>】`  

Only cite relevant, contentful lines — never blank lines.

If referencing code changes or test results in PR summaries, prefer **file citations**; use terminal citations only when output verification is required.

### 8.3 Git Instructions for Agents

- Commit using `git` (no untracked changes).  
- Fix pre-commit issues before retrying.  
- Do not amend existing commits; create new ones.  
- Confirm with `git status` before finishing.  

### 8.4 Testing Protocol for Agents

- Follow **test-first** development: add or update tests before writing new code.  
- For bug fixes, add a failing test first, then implement the fix.  
- Do not waive required PR tests. For authorized direct pushes, select local
  checks and document deferred evidence through the common checkpoint route.

### 8.5 Programmatic Checks for Agents

This section defines automated consistency checks to be performed by AI or CI agents before merging changes.  
To be extended in future versions, it may include:

- Verification of documentation coverage.  
- Automatic code style and dependency audits.  
- Validation of cross-repo synchronization for shared components.  

### 8.6 Authorization

Use the common authorization and principal-maintainer contribution route. Existing
explicit authorization within the same scope persists across commits and ordinary
documentation/configuration edits; local workflow defaults add no approval round.

Principal-maintainer workspace instruction (2026-11-06): authorized development
uses direct commits and pushes without requiring a PR. Incremental commits carry
`[skip ci]`, grouping remote CI into validation checkpoints. Run the applicable
local checks and record deferred evidence; a skipped run does not qualify a
release, the full suite or a support matrix.

---

## 9. Maintenance Reminders

- After any change, verify if documentation, examples, or tests must be updated.  
- After any change, verify if any `AGENTS.md` or `README.md` need to be updated for consistency.  
- Regularly review CI configurations for dependency or policy drift.  
- Keep this file specific to this repository; synchronize only registered canonical guides through their official owner.

---

## Component qualification

Track this member's source qualification and public-delivery evidence in
`uibcdf/topomt#16`. The common Python/support
requirements and actual component metadata retain their separate authority.

## Registered integration guides

Read the registered consumer guides when working on their respective boundaries:

- `SMONITOR_GUIDE.md`
- `DEPDIGEST_GUIDE.md`
- `ARGDIGEST_GUIDE.md`
- `PYUNITWIZARD_GUIDE.md`
