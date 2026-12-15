"""Compare triangular incidence against independent exhaustive intersections."""

from copy import deepcopy
from dataclasses import replace
from fractions import Fraction as F
from itertools import product

import pytest

from devtools.reference_validator.center_hull import clip_certificate, hull_certificate
from devtools.reference_validator.hull_model import CenterSource, HullLimits
from devtools.reference_validator.model import Box, HullDomain, Model, point
from devtools.reference_validator.verify import center_hull as reader
from devtools.reference_validator.verify.polytope import (
    _decode_plane,
    _result,
    _vertices,
)


def _source(xyz):
    rows = tuple(point(p) for p in xyz)
    return CenterSource(rows, tuple(reversed(range(len(rows)))), 'a' * 64)


OCT = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]


@pytest.mark.parametrize(
    'xyz',
    [
        [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)],
        [*OCT, (0, 0, 0)],
        [(F(i, 7), F(i * i, 11), F(i**3, 13)) for i in range(-5, 6)],
    ],
)
def test_triangular_facets_match_exhaustive_vertices_faces_volume_and_order(xyz):
    source = _source(xyz)
    proof = hull_certificate(source)
    planes = tuple(_decode_plane(row['coefficients']) for row in proof['facets'])
    expected = _result(_vertices(planes, HullLimits()), planes)
    actual = reader.verify_hull(source, proof, limits=HullLimits(max_plane_triples=1))
    assert actual['trusted_geometry'] == 'rational-triangular-incidence/1'
    for key, value in expected.items():
        assert actual[key] == value


@pytest.mark.parametrize(
    'xyz',
    [
        list(product((-1, 1), repeat=3)),
        [*OCT, OCT[0]],
        [*OCT, (F(1, 3),) * 3],
        [*OCT, (F(1, 2), F(1, 2), 0)],
    ],
)
def test_nontriangular_or_duplicate_sources_need_the_bounded_general_proof(xyz):
    source = _source(xyz)
    proof = hull_certificate(source)
    assert (
        reader.verify_hull(source, proof)['trusted_geometry']
        == 'rational-halfspace-vertices/1'
    )
    with pytest.raises(ValueError, match='triple'):
        reader.verify_hull(
            source,
            proof,
            limits=HullLimits(max_plane_triples=1, max_triangular_facets=244),
        )


def test_triangle_permission_does_not_raise_clip_or_general_limits():
    source = _source(OCT)
    proof = hull_certificate(source)
    with pytest.raises(ValueError, match='facet'):
        reader.verify_hull(source, proof, limits=HullLimits(max_facets=7))
    explicit = HullLimits(max_facets=7, max_triangular_facets=8)
    reader.verify_hull(source, proof, limits=explicit)
    with pytest.raises(ValueError, match='triple'):
        clip_certificate(
            source, proof, Box(point((-1, -1, -1)), point((1, 1, 1))), limits=explicit
        )


@pytest.mark.parametrize('bad', [True, -1, 245, 1.5])
def test_triangular_ceiling_is_bounded_and_integral(bad):
    with pytest.raises(ValueError):
        HullLimits(max_triangular_facets=bad)


def test_triangular_vertex_inventory_and_support_witness_are_still_checked():
    source = _source(OCT)
    proof = hull_certificate(source)
    for column in ('ids', 'coefficients', 'vertices', 'witness'):
        wrong = deepcopy(proof)
        face = wrong['facets'][0]
        if column == 'ids':
            face['source_ids'] = [0, 1, 2]
        elif column == 'coefficients':
            face['coefficients'][3] = '2'
        elif column == 'vertices':
            wrong['vertex_source_ids'].pop()
        else:
            wrong['affine_witness'][0] = True
        with pytest.raises(ValueError):
            reader.verify_hull(source, wrong)


def test_construct_once_but_recheck_detached_input(monkeypatch):
    calls = []
    check = reader._hull

    def observe(*args, **kwargs):
        calls.append(1)
        return check(*args, **kwargs)

    monkeypatch.setattr(reader, '_hull', observe)
    model = Model.from_spheres(
        OCT, [1] * 6, 0, domain=Box(point((-2, -2, -2)), point((2, 2, 2)))
    ).with_center_hull()
    assert len(calls) == 1
    assert Model.from_record(model.to_record()) == model
    assert len(calls) == 2
    assert replace(model, probe=F(1)).domain is model.domain
    assert len(calls) == 2


def test_island_requires_explicit_incidence_budget_and_keeps_the_received_model():
    from devtools.benchlab.catalog_reference import catalog_hull_model
    from devtools.benchlab.catalog_topology import PDBS, read_reference

    name = 'void_with_island'
    receipt = read_reference(name)
    limits = HullLimits(max_triangular_facets=244)
    first, second = receipt['profiles']
    model = catalog_hull_model(PDBS[name], receipt, first, hull_limits=limits)
    assert isinstance(model.domain, HullDomain)
    assert len(model.domain.planes) == 244 and len(model.domain.vertices) == 124
    assert model.digest == first['checked_center_hull_model_sha256']
    assert (
        replace(model, probe=F(*map(int, second['probe_nm']))).digest
        == second['checked_center_hull_model_sha256']
    )
    with pytest.raises(ValueError, match='facet'):
        Model.from_record(model.to_record())
    assert Model.from_record(model.to_record(), hull_limits=limits) == model
    record = model.to_record()
    record['domain']['certificate']['vertex_source_ids'].pop()
    with pytest.raises(ValueError, match='vertex'):
        Model.from_record(record, hull_limits=limits)


def test_larger_source_is_explicit_and_limited_to_full_triangular_hulls():
    extra = [(F(i, 512), 0, 0) for i in range(378)]
    source = _source([*OCT, *extra])
    assert len(source.centers) == 384
    for size, facets in [(385, 244), (384, 0), (257, 3)]:
        with pytest.raises(ValueError):
            HullLimits(max_centers=size, max_triangular_facets=facets)
    with pytest.raises(ValueError, match='center'):
        hull_certificate(source, limits=HullLimits(max_triangular_facets=244))
    limits = HullLimits(max_centers=384, max_triangular_facets=244)
    proof = hull_certificate(source, limits=limits)
    result = reader.verify_hull(source, proof, limits=limits)
    assert result['trusted_geometry'] == 'rational-triangular-incidence/1'
    assert result['checker_limits']['max_centers'] == 384
    with pytest.raises(ValueError, match='center'):
        reader.verify_hull(source, proof)
    with pytest.raises(ValueError, match='triangular'):
        hull_certificate(_source([*OCT, *extra[:-1], extra[0]]), limits=limits)
    with pytest.raises(ValueError, match='triangular'):
        hull_certificate(
            source, limits=HullLimits(max_centers=384, max_triangular_facets=7)
        )
    with pytest.raises(ValueError, match='center'):
        reader.verify_hull(source, {'kind': 'center_hull_clip'}, limits=limits)
