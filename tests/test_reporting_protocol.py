import subprocess
import sys
from pathlib import Path

from devtools import devguide_reports


def test_new_forgejo_issue_and_historical_number_keep_their_own_targets(monkeypatch):
    monkeypatch.syspath_prepend(str(devguide_reports.ROOT / 'devtools'))
    from devguide_index import _issue_link

    internal = 'https://git.uibcdf.org/MolI/topomt/issues/41'
    historical = 'uibcdf/topomt#41'
    assert devguide_reports.OWN_ISSUE.fullmatch(internal)
    assert devguide_reports.OWN_ISSUE.fullmatch(historical)
    assert _issue_link(internal) == f'[#41]({internal})'
    assert (
        _issue_link(historical) == '[#41](https://github.com/uibcdf/topomt/issues/41)'
    )
    other = 'https://git.uibcdf.org/MolI/MolSysSuite/issues/108'
    assert not devguide_reports.OWN_ISSUE.fullmatch(other)
    assert devguide_reports.ISSUE.fullmatch(other)


def test_devguide_records_and_generated_indexes_are_valid():
    root = Path(__file__).resolve().parents[1]
    result = subprocess.run(
        [sys.executable, 'devtools/devguide_index.py', '--check'],
        cwd=root,
        capture_output=True,
        text=True,
    )

    assert result.returncode == 0, result.stdout + result.stderr


def test_resolved_guards_address_declared_tests():
    assert (
        devguide_reports.validate_guard(
            'tests/test_import.py::test_molsysviewer_topomt_exports_lifecycle_hooks'
        )
        == []
    )
    assert devguide_reports.validate_guard(
        'tests/test_import.py::test_nonexistent_lifecycle_guard'
    )
