"""Dependency contract tests for TopoMT packaging and optional features."""

import tomllib

import numpy as np
import pytest
from packaging.requirements import Requirement

from topomt._private.smonitor import LibraryNotFoundError

CORE_DEPENDENCIES = {
    'argdigest',
    'depdigest',
    'molsysmt',
    'numpy',
    'pyunitwizard',
    'scipy',
    'smonitor',
}


def test_argdigest_requires_the_qualified_dispatch_contract():
    with open('pyproject.toml', 'rb') as file:
        project = tomllib.load(file)['project']
    requirement = next(
        Requirement(value)
        for value in project['dependencies']
        if Requirement(value).name == 'argdigest'
    )
    assert '0.16.0' not in requirement.specifier
    assert '0.17.0' in requirement.specifier
    assert '0.18.0' in requirement.specifier


def test_pyproject_declares_core_dependencies_and_extras():
    with open('pyproject.toml', 'rb') as file:
        pyproject = tomllib.load(file)

    dependencies = {
        Requirement(requirement).name
        for requirement in pyproject['project']['dependencies']
    }
    assert CORE_DEPENDENCIES <= dependencies
    assert 'networkx' not in dependencies
    assert 'nglview' not in dependencies
    assert 'py3Dmol' not in dependencies

    extras = pyproject['project']['optional-dependencies']
    assert extras['centerline'] == ['networkx']
    assert extras['alphaspace2'] == ['mdtraj']
    assert extras['pocketeer'] == ['biotite']
    assert extras['third-party'] == ['topomt[alphaspace2,pocketeer]']
    assert set(extras['tools']) == {'scikit-image', 'scikit-learn'}
    assert extras['viewer'] == ['molsysviewer', 'topomt[centerline]']


def test_depdigest_inventory_tracks_feature_dependencies_only():
    from topomt._depdigest import LIBRARIES, MAPPING

    assert LIBRARIES['numpy']['type'] == 'hard'
    assert LIBRARIES['scipy']['type'] == 'hard'
    assert LIBRARIES['molsysmt']['type'] == 'hard'

    assert LIBRARIES['networkx']['type'] == 'soft'
    assert LIBRARIES['skimage']['pypi'] == 'scikit-image'
    assert LIBRARIES['sklearn']['pypi'] == 'scikit-learn'
    assert LIBRARIES['mdtraj']['type'] == 'soft'
    assert LIBRARIES['biotite']['type'] == 'soft'

    assert 'argdigest' not in LIBRARIES
    assert 'smonitor' not in LIBRARIES
    assert 'nglview' not in LIBRARIES
    assert 'py3Dmol' not in LIBRARIES

    assert MAPPING['networkx_Graph'] == 'networkx'
    assert MAPPING['sklearn_neighbors'] == 'sklearn'
    assert MAPPING['mdtraj_load'] == 'mdtraj'
    assert MAPPING['biotite_structure'] == 'biotite'


def _raise_missing_dependency(
    module_name, pypi_name=None, caller=None, exception_class=ImportError, **kwargs
):
    raise exception_class(library=pypi_name or module_name, caller=caller)


def test_channel_skeleton_reports_missing_networkx_cleanly(patch_dependency):
    from topomt.dfnd.centerline import channel_skeleton

    patch_dependency(_raise_missing_dependency)

    with pytest.raises(LibraryNotFoundError):
        channel_skeleton(raw={}, component={})


def test_thickness_profile_reports_missing_sklearn_only_for_fallback(patch_dependency):
    from topomt.tools.features.channels.profiles import thickness_profile

    patch_dependency(_raise_missing_dependency)

    centers = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    axis = np.array([1.0, 0.0, 0.0])

    with pytest.raises(LibraryNotFoundError):
        thickness_profile(centers, axis)

    _bin_centers, profile = thickness_profile(
        centers,
        axis,
        neighbor_pairs=np.array([[0, 1]]),
        n_bins=2,
    )
    assert profile.shape == (2,)


def test_backend_entry_points_report_missing_optional_libraries(patch_dependency):
    from topomt.third_party.alphaspace2.library import (
        get_topography as alphaspace2_library,
    )
    from topomt.third_party.pocketeer._native_impl import pocketeer

    patch_dependency(_raise_missing_dependency)

    with pytest.raises(LibraryNotFoundError):
        alphaspace2_library(molecular_system=object())

    with pytest.raises(LibraryNotFoundError):
        pocketeer(molecular_system=None)


def test_dependency_probe_intercepts_decorated_calls(patch_dependency):
    from depdigest import dep_digest

    checked = []

    def record(module_name, **kwargs):
        checked.append(module_name)

    @dep_digest('networkx')
    def probe():
        return 'called'

    patch_dependency(record)
    assert probe() == 'called'
    assert checked == ['networkx']


def test_dependency_probe_preserves_optional_attribution(patch_dependency):
    from topomt import _ackredit

    ackredit = pytest.importorskip('ackredit')

    def unexpected(module_name, **kwargs):
        pytest.fail(f'Unexpected feature dependency: {module_name}')

    patch_dependency(unexpected)
    assert _ackredit.backend() is ackredit
