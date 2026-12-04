"""Installed-backend selection and exact public DFND parity."""

import pytest
import pyunitwizard as puw

import topomt as tpm
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import DFNDQuery


def _system(name):
    return str(tpm.systems[name][f'{name}.pdb'])


def test_rust_backend_reports_an_absent_extension(monkeypatch):
    from topomt.dfnd import available_dfnd_backends
    from topomt.dfnd.core import _native_clipping

    def missing(name):
        raise ModuleNotFoundError(name=name)

    monkeypatch.setattr(_native_clipping, 'import_module', missing)
    query = DFNDQuery(connectivity_policy='shared_faces')
    assert available_dfnd_backends() == ('python',)
    with pytest.raises(ImportError, match='topomt-dfnd-rust'):
        tpm.get_topography(
            _system('regular_tetrahedron'), method='dfnd', query=query, backend='rust'
        )


def test_rust_backend_reports_a_broken_installation(monkeypatch):
    from topomt.dfnd import available_dfnd_backends
    from topomt.dfnd.core import _native_clipping

    def broken(name):
        raise ImportError('broken extension')

    monkeypatch.setattr(_native_clipping, 'import_module', broken)
    with pytest.raises(ImportError, match='broken extension'):
        available_dfnd_backends()
    query = DFNDQuery(connectivity_policy='shared_faces')
    topo = tpm.get_topography(
        _system('regular_tetrahedron'), method='dfnd', query=query
    )
    assert topo.dfnd.dfn.region_graph['cells']


@pytest.mark.parametrize(
    ('options', 'message'),
    [
        ({'backend': 'unknown'}, 'backend'),
        ({'workers': True}, 'positive integer'),
        ({'workers': 2}, 'Rust'),
        ({'backend': 'rust'}, 'shared_faces'),
    ],
)
def test_dfnd_backend_options_reject_unsupported_combinations(options, message):
    with pytest.raises((ArgumentError, ValueError), match=message):
        tpm.get_topography(_system('regular_tetrahedron'), method='dfnd', **options)


@pytest.mark.parametrize(
    ('name', 'radius', 'workers'),
    [
        ('separated_gates', 1.4, 1),
        ('parallel_passages', 1.4, 2),
        ('parallel_passages', 20.0, 2),
    ],
)
def test_installed_rust_backend_preserves_strict_graph_and_dry_banks(
    name, radius, workers
):
    from devtools.benchlab.frame_preparation import fingerprints
    from topomt.dfnd import available_dfnd_backends

    if 'rust' not in available_dfnd_backends():
        pytest.skip('requires the installed topomt-dfnd-rust wheel')
    system = _system(name)
    probe = puw.quantity(radius, 'angstroms')
    query = DFNDQuery(probe_radius=probe, connectivity_policy='shared_faces')
    python = tpm.get_topography(system, method='dfnd', query=query)
    rust = tpm.get_topography(
        system, method='dfnd', query=query, backend='rust', workers=workers
    )
    assert fingerprints(rust) == fingerprints(python)
    rebuilt = rust.dfnd.at_probe(probe, backend='rust', workers=workers)
    assert rebuilt.raw == python.dfnd.raw
    if radius == 20.0:
        assert (
            sum(len(bank.node_indices) for bank in rust.dfnd.dfn.components.dry) == 28
        )
