# TopoMT development documentation

## Resume DFND development

Start from `origin/main` in the TopoMT Forgejo checkout and activate
`MolI_dev@3.14`. The
[current BenchLab handoff](DFND/notebook_laboratory_checkpoint.md#where-to-resume-implementation)
gives the local checks, frozen evidence and acceptance criteria for
the next DFND experiment. The
[23 December checkpoint](DFND/notebook_laboratory_checkpoint.md#23-december-2026-resumption-checks)
records the last pause and its original validation commands. This
synthetic work uses versioned inputs and receipts from the checkout. The
[DFND-to-Topography route](topography_implementation_route.md#complete-the-static-dfnd-to-topography-flow)
tracks the wider implementation.

For triangulation, resume with SciPy/Qhull as the operational reference.
The [T-Rux replay and receiving notes](DFND/trux_receiving_contract.md#december-2026-replay-records)
identify the opt-in path, its dated pilot and the latest measured strict
replay. Check the loaded native provider before collecting new timings.

The [Topography contract](topography_conceptual_contract.md) describes public findings.
Superseded proposals are indexed in the [design archive](design_archive/README.md).

## Checkout and working records

Use the [Forgejo receiving checkpoint](forgejo_receiving_2026_11_20.md)
for the current checkout, recovered local work, private development assets and
`MolI_dev@3.14` environment. Internal development has resumed through Forgejo;
GitHub remains unavailable and must not be contacted.
The [retirement checkpoint](forgejo_retirement_2026_11_20.md) records removal of
the former `repos@uibcdf/topomt` checkout and the completed continuity checks.
The [shared development data guide](shared_development_data.md) gives the
Ixtlilton storage paths for unversioned datasets and retained run evidence.

[Issue tracking](ISSUE_TRACKING.md) records the internal tracker,
GitHub issue mappings and recovery status.

The [DFND corrections checkpoint](DFND/corrections/README.md) explains the
split-tetrahedron problem, the separator pilot and how to verify a native fix.

Continue with [the developer-guide index](index.md) and [onboarding](onboarding.md).
The [2026-11-16 pause checkpoint](checkpoint_2026_11_16_github_pause.md) retains
historical source/evidence and unfinished validator work. For a future transfer,
read [the migration handoff](migration_handoff.md) together with the current
receiving checkpoint; its older GitHub commands are historical procedures.
