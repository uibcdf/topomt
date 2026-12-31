"""Compare exact planar and folded mouth support on frozen BenchLab controls."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise
from pathlib import Path

import topomt as tpm
from devtools.benchlab import bent_trench_sections as sections
from devtools.benchlab import bent_trench_width as trench
from devtools.benchlab import folded_mouth_frames as folded
from devtools.benchlab import inferred_course_extent as inferred
from devtools.benchlab import local_wet_shape as local
from devtools.benchlab import trench_course_review as review
from devtools.benchlab.fixed_course_extent import _overlap
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.probe_access_volumes import native_result
from devtools.benchlab.shallow_section_routes import _course_on_polygon
from devtools.benchlab.well_collar import _bounds
from devtools.benchlab.wet_route_and_lineage import _route_view
from devtools.benchlab.wet_support_selection import _atlas
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core.probe_regions import _cap, along
from topomt.dfnd.mouth_charts import supporting_charts

PROTOCOL = '314196eb6bf727f237f9ce8114a46f93e4e306143046a6c491bcb98ed30f7ddf'


def charts_for(topo, feature_id):
    """Read exact support by physical opening on a captured feature."""
    graph = topo.dfnd.dfn.region_graph
    network = topo.dfnd.network
    openings = topo.get_feature_depth_profile(feature_id)['openings']
    atoms = dict(
        zip(map(int, network.atom_indices_map), network.atom_coords, strict=True)
    )
    patches = {row['id']: row for row in graph['patches']}
    return {
        oid: supporting_charts(atoms, (patches[i] for i in entry['patch_ids']))
        for oid, entry in openings.items()
    }


def _inset_polygon(boundary, height):
    vertices = {p for p in boundary if p[2] == height}
    # Intersections with all vertex pairs are inside the hull. The set
    # includes every true hull-edge intersection, hence its exact cap.
    for p, q in combinations(boundary, 2):
        if min(p[2], q[2]) < height < max(p[2], q[2]):
            vertices.add(point(along(p, q, (height - p[2]) / (q[2] - p[2]))))
    return _cap(vertices, (0, 0, -1))


def clipped_trench() -> Model:
    """Remove the remote lattice corner without touching either reference strip."""
    model = trench.fixture()
    return replace(
        model,
        atoms=tuple(
            a for a in model.atoms if a.center[0] - a.center[1] >= -16 * trench.H
        ),
        source_sha256=PROTOCOL,
    )


def _clipped_boundary(model):
    """Prove the pentagonal prism by containment and all ten extreme sites."""
    h = trench.H
    ring = [(-9, -2), (3, -2), (3, 10), (-6, 10), (-9, 7)]
    vertices = tuple(point((i * h, j * h, k * h)) for i, j in ring for k in (0, 4))
    centers = {a.center for a in model.atoms}
    if not set(vertices) <= centers or any(x - y < -16 * h for x, y, _ in centers):
        raise ArithmeticError('The retained sites do not prove the clipped hull')
    # The added face is covered by its own rectangular lattice with
    # pitch sqrt(2)*h along the edge and h vertically. Thus no free
    # ray or path can enter the excluded corner of the enclosing box.
    face = {
        point((i * h, (i + 16) * h, k * h)) for i in range(-9, -5) for k in range(5)
    }
    if not face <= centers or any(a.radius + model.probe != h for a in model.atoms):
        raise ArithmeticError('The additional hull face needs its covering lattice')
    return vertices


def _qualified_extent(topo, parent, model, evidence):
    _, windows = inferred._projections(evidence)
    if len(windows) != 2 or {
        (w['shape'], w['axis'], w['monotone']) for w in windows
    } != {('cleft_candidate', 0, True), ('groove_candidate', 1, True)}:
        return dict(status='unresolved_windows')
    reference = inferred._read(
        inferred.REFERENCE_CASE / 'right_angle_v1.json.gz',
        inferred.REFERENCES['right_angle'],
    )
    for core in reference['cores'].values():
        low, high = map(sections._from_record, (core['lower_nm'], core['upper_nm']))
        if (
            low[0] - high[1] < -16 * trench.H
            or inferred._box_margin(model, Box(low, high)) <= 0
        ):
            raise ArithmeticError('The original independent clear box did not transfer')
    paths = inferred._run_paths(evidence, {'windows': windows})
    result = inferred._measure_on_capture('right_angle', model, topo, paths)
    if result['status'] != 'passed':
        return result
    cuts = [
        (puw.quantity(sections._from_record(p), 'nm'), row['normal'])
        for row in result['coarse_planes']
        for p in row['stations_nm']
    ]
    partition = topo.get_feature_joint_partition(parent, cuts)
    reading = topo.get_feature_shape_extents(
        parent,
        cuts,
        result['assignments'],
        topo.get_feature_spatial_support(parent),
        partition['partition_key'],
    )
    expected = result['layouts']['coarse']['volumes_nm3']
    groups = dict(
        reading['observations'],
        unassigned=reading['unassigned'],
        overlap=reading['competing'],
    )
    reported = {}
    for label, row in groups.items():
        bounds = _bounds(row['volume_interval'], 'nm**3')
        _overlap(bounds, tuple(map(F, expected[label])))
        reported[label] = dict(row, volume_interval=list(map(str, bounds)))
    result['readback'] = dict(partition_key=reading['partition_key'], groups=reported)
    return result


def _nonrectangular():
    model = clipped_trench()
    boundary = _clipped_boundary(model)
    network, raw = native_result(model, backend='python')
    topo = _topography_from_dfnd_result(None, network, raw)
    (parent,) = [p.feature_id for p in topo.values() if p.feature_type == 'pocket']
    ((opening, (chart,)),) = charts_for(topo, parent).items()
    if chart['normal'] != (0, 0, 1) or len(chart['polygon_nm']) != 5:
        raise ArithmeticError('The clipped control needs a pentagonal roof')
    roof = chart['offset_nm']
    height = roof - model.probe / 2
    polygon = _inset_polygon(boundary, height)
    route, pieces, vertices = _course_on_polygon(_atlas(model), polygon, (0, 0, -1))
    if len(route) < 2 or not all(
        segment_is_free(model, a, b) for a, b in pairwise(route)
    ):
        raise ArithmeticError('The nonrectangular section needs a checked course')
    spans = inferred.stable_spans(
        review._scale_replay(
            model, local._measure_spans(model, route, model.probe, roof_z=roof), height
        )
    )
    runs = local._supported_runs(spans)
    # Project the withheld middle halves only after accepting local runs.
    expected = trench._strip_paths()
    cores = {}
    for axis, label in enumerate(('cleft', 'groove')):
        a, b = expected['horizontal' if axis == 0 else 'vertical']
        lo, hi = (3 * a[axis] + b[axis]) / 4, (a[axis] + 3 * b[axis]) / 4
        alternatives = [
            sorted(F(r[edge][axis]) for edge in ('start_nm', 'stop_nm'))
            for r in runs
            if r['shape'] == f'{label}_candidate'
        ]
        cores[label] = any(u <= lo < hi <= v for u, v in alternatives)
    # Covering a core along its axis is a necessary location check. It
    # does not substitute for independent admission of an entire volume.
    elbow = (F(0), F(0))
    elbow_claimed = {
        r['shape']: min(F(r['start_nm'][i]), F(r['stop_nm'][i]))
        <= elbow[i]
        <= max(F(r['start_nm'][i]), F(r['stop_nm'][i]))
        for r, i in ((r, 0 if r['shape'] == 'cleft_candidate' else 1) for r in runs)
    }
    evidence = dict(path_nm=[list(map(str, p)) for p in route], spans=spans, runs=runs)
    return dict(
        parent=parent,
        opening=opening,
        model_sha256=model.digest,
        state=_state(topo, raw),
        hull_chart_vertices=len(chart['polygon_nm']),
        free_section_pieces=pieces,
        section_vertices=vertices,
        route_nm=evidence['path_nm'],
        route_check=_route_view(topo, parent, route),
        runs=runs,
        core_projection=cores,
        elbow_claimed=elbow_claimed,
        physical_extent=_qualified_extent(topo, parent, model, evidence),
    )


def _competing_openings():
    topo = tpm.get_topography(
        str(tpm.demo['synthetic']['thin_tube_r35.pdb']),
        method='dfnd',
        connectivity_policy='shared_faces',
        probe_radius=puw.quantity(1.4, 'angstroms'),
    )
    (channel,) = topo.get_features(by='type', value='channel')
    charts = charts_for(topo, channel.feature_id)
    if len(charts) != 2:
        raise ArithmeticError('The competing control must retain two physical mouths')
    return dict(
        feature_id=channel.feature_id,
        status='multiple_mouth_choices',
        charts_per_opening={key: len(rows) for key, rows in charts.items()},
    )


def study() -> dict:
    """Qualify planar course recovery and retain scoped reasons for abstention."""
    protocol = (
        trench.ROOT
        / 'devguide/design_archive/dfnd/mouth_charts_transfer_protocol_v1.md'
    )
    if sha256(protocol.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The reserved mouth chart protocol changed')
    return dict(
        schema='topomt.benchlab.mouth-chart-transfer/1',
        protocol_sha256=PROTOCOL,
        nonrectangular=_nonrectangular(),
        folded=folded.study()['profiles'],
        competing=_competing_openings(),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study())
