"""Intersect captured dry-relief polyhedra across different subdivisions."""

import json
from dataclasses import replace
from fractions import Fraction as F
from itertools import product

from topomt._ackredit import _payload, operation
from topomt.topography.dry_relief_support import (
    DryReliefAssessment,
    DryReliefCandidateGroup,
    DryReliefCandidateLink,
    DryReliefComparison,
    DryReliefDirectionComparison,
    DryReliefDiscovery,
)

from .core._homogeneous import homogeneous
from .core.probe_regions import Partition
from .dry_relief import _clipped, _convex_piece, _oriented_face_vertices, _vertex_mean


def _qualified(assessment):
    support = assessment.support
    if (
        assessment.status != 'measured'
        or support is None
        or support.context != assessment.context
        or support.kind != 'dry_relief_volume'
        or assessment.volume_nm3 is None
        or assessment.volume_nm3 <= 0
        or sum(c.volume_nm3 for c in assessment.carriers) != assessment.volume_nm3
    ):
        raise ValueError('Extent comparison requires two qualified dry relief volumes.')
    return support, assessment.volume_nm3


def _pieces(assessment):
    for carrier in assessment.carriers:
        for piece in carrier.pieces:
            vertices = {p for face in piece.faces_nm for p in face}
            bounds = tuple(
                (min(axis), max(axis)) for axis in zip(*vertices, strict=True)
            )
            shell = tuple(tuple(map(homogeneous, face)) for face in piece.faces_nm)
            planes = tuple(
                sorted(_oriented_face_vertices(shell, _vertex_mean(vertices)))
            )
            yield shell, bounds, planes


def _intersection(first, second):
    common = F(0)
    # Each already qualified support is a union of pieces with disjoint
    # interiors. Positive pair intersections therefore also partition
    # the common volume, even if none of the mesh carrier IDs coincide.
    for (shell, bounds, _), (_, other_bounds, planes) in product(
        _pieces(first), _pieces(second)
    ):
        if all(
            max(lo, other_lo) < min(hi, other_hi)
            for (lo, hi), (other_lo, other_hi) in zip(bounds, other_bounds, strict=True)
        ):
            common += _convex_piece(_clipped(shell, planes))[1]
    return common


def _compare_dry_extents(
    first: DryReliefAssessment, second: DryReliefAssessment
) -> DryReliefComparison:
    first_support, first_volume = _qualified(first)
    second_support, second_volume = _qualified(second)
    with operation(
        'component_analysis', target='topomt.DryReliefAssessment.compare_extent'
    ) as state:
        common = _intersection(first, second)
        if not 0 <= common <= min(first_volume, second_volume):
            raise ArithmeticError('The exact intersection exceeds a captured extent.')
        report = DryReliefComparison(
            first_support, second_support, first_volume, second_volume, common
        )
        state['result'] = report
    return replace(report, attribution_json=json.dumps(_payload(state), sort_keys=True))


def _measured_candidates(discovery):
    measured = {}
    for i, candidate in enumerate(discovery.candidates):
        if candidate.context != discovery.context or candidate.axis != discovery.axis:
            raise ValueError('A candidate must belong to its captured discovery.')
        if candidate.status == 'measured':
            _qualified(candidate)
            measured[i] = {c.tetrahedron_id for c in candidate.carriers}
    return measured


def _compare_directional_candidates(
    first: DryReliefDiscovery, second: DryReliefDiscovery
) -> DryReliefDirectionComparison:
    if first.context != second.context:
        raise ValueError('Directional comparison requires the same captured query.')
    if 'unsupported_geometry' in (first.status, second.status):
        raise ValueError(
            'Both directions need a qualified reference for candidate comparison.'
        )

    with operation(
        'component_analysis', target='topomt.DryReliefDiscovery.compare_candidates'
    ) as state:
        a, b = _measured_candidates(first), _measured_candidates(second)
        partition = Partition([(0, i) for i in a] + [(1, j) for j in b])
        links = []
        for i, j in product(a, b):
            if a[i].isdisjoint(b[j]):
                continue
            extents = _compare_dry_extents(first.candidates[i], second.candidates[j])
            if extents.intersection_nm3:
                links.append(DryReliefCandidateLink(i, j, extents))
                partition.join((0, i), (1, j))
        groups = []
        for component in partition.groups():
            if len(component) > 1:
                groups.append(
                    DryReliefCandidateGroup(
                        tuple(i for side, i in component if side == 0),
                        tuple(i for side, i in component if side == 1),
                    )
                )
        report = DryReliefDirectionComparison(
            first.context,
            first.axis,
            second.axis,
            tuple(links),
            tuple(groups),
            tuple(sorted(a.keys() - {link.first_index for link in links})),
            tuple(sorted(b.keys() - {link.second_index for link in links})),
            tuple(sorted(set(range(len(first.candidates))) - a.keys())),
            tuple(sorted(set(range(len(second.candidates))) - b.keys())),
        )
        state['result'] = report
    return replace(report, attribution_json=json.dumps(_payload(state), sort_keys=True))
