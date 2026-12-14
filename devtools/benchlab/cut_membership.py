"""Bound chamber and arm membership across the registered staggered window cuts."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import branch_mesh, branch_support
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.chamber_boundary_sections import DIRECTIONS
from devtools.benchlab.fixed_sections import SUPPORT
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_chamber_windows import BUDGET
from devtools.benchlab.local_chamber_windows import PROTOCOL as LOCAL
from devtools.benchlab.multiarm_chamber import CASE, reserve
from devtools.benchlab.probe_access_volumes import _sum, native_data
from devtools.benchlab.regional_volumes import agree, regional_volumes
from devtools.benchlab.two_chamber_tube import reference_model
from devtools.benchlab.unequal_necks import _bounds
from devtools.benchlab.window_partition import _chamber_cut, _clipped
from devtools.reference_validator.model import Box, point
from devtools.reference_validator.verify._interval import _Interval
from devtools.reference_validator.verify.geometry import contains
from topomt._ackredit import attributed
from topomt.dfnd._component_graph import _partition
from topomt.dfnd.mouth_profile import _crossing_kernel

PROTOCOL = '3982282c56f1b3af970bd82f27ce95353d51caaf21799752606e2baaaf9a032e'
SOURCES = {
    'wide': '2b6e0f8ada71cd53eb6ed3362c8894361e623f6b1e30a349054254b03e612999',
    'tight': '986a5a16659afa668cea98764409ffd979670acc5c22fcdec7f5b1c2530c9b11',
    'tube': '870918f1fa8036607347a885f1a593204ad652486ebd74efec570af9fb83a873',
}


def _interval(pair):
    return _Interval(*map(F, pair))


def _record(volume):
    return _bounds(volume.lower, volume.upper)


def summarize(volumes: dict[str, _Interval], cuts: dict) -> dict:
    """Retain joint assignments alongside the bounds for each individual owner."""
    if not cuts or not volumes or any(v.lower <= 0 for v in volumes.values()):
        raise ValueError('Expected nonempty cuts and positive clips')
    owners = next(iter(cuts.values())).keys()

    def support(pieces):
        return dict(clips=sorted(pieces), nm3=_record(_sum(volumes[p] for p in pieces)))

    assignments = {}
    for key, part in cuts.items():
        flat = [p for group in part.values() for p in group]
        if (
            part.keys() != owners
            or not all(part.values())
            or sorted(flat) != sorted(volumes)
        ):
            raise ValueError(
                'Each partition must assign every clip exactly once to the same set of owners'
            )
        assignments[key] = {k: support(pieces) for k, pieces in part.items()}

    summaries = {}
    for owner in owners:
        groups = {key: set(part[owner]) for key, part in cuts.items()}
        fixed = set.intersection(*groups.values())
        possible = set.union(*groups.values())
        values = [_interval(row[owner]['nm3']) for row in assignments.values()]
        row = dict(
            variable=support(possible - fixed),
            range_nm3=[
                str(min(v.lower for v in values)),
                str(max(v.upper for v in values)),
            ],
        )
        for name, group in [('fixed', fixed), ('possible', possible)]:
            row[name] = dict(
                **support(group),
                attained_by=sorted(k for k, v in groups.items() if v == group),
            )
        summaries[owner] = row
    return dict(cuts=assignments, owners=summaries)


def inputs(variant: str) -> dict:
    """Receive the frozen local study and restore integral face indices."""
    data = _read(CASE / f'local_{variant}_v1.json.gz', SOURCES[variant])
    if (
        sha256((CASE / 'cut_membership_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
        or data['protocol_sha256'] != LOCAL
    ):
        raise ValueError('Unexpected membership or station protocol')
    graph = data['partition']
    graph['hull_faces'] = {int(k): v for k, v in graph['hull_faces'].items()}
    return data


def clips(graph: dict) -> tuple[list[str], dict[str, Box]]:
    """Name full positive boxes by position relative to the central box."""
    axes = [list(map(F, axis)) for axis in graph['axes_nm']]
    cells = [node['cell'] for node in graph['nodes']]
    if graph['positive_clips'] != [[cell, 1] for cell in cells] or graph[
        'open_components'
    ] != [list(range(len(cells)))]:
        raise ValueError(
            'Need one component per positive clip and one connected hull interior'
        )
    anchors = graph['anchors']
    boxes = {}
    for i, cell in enumerate(cells):
        if 'center' in anchors:
            center = cells[anchors['center']]
            delta = [
                (k, b - a)
                for k, (a, b) in enumerate(zip(center, cell, strict=True))
                if a != b
            ]
            name = 'center'
            if delta:
                ((axis, shift),) = delta
                (arm,) = [
                    k
                    for k, d in DIRECTIONS.items()
                    if d == (axis, 1 if shift > 0 else -1)
                ]
                name = f'{arm}_{abs(shift)}'
        else:
            (name,) = [k for k in ('left', 'right') if anchors[k] == i]
        lo, hi = [
            point([axis[j + side] for axis, j in zip(axes, cell, strict=True)])
            for side in (0, 1)
        ]
        if name in boxes:
            raise ValueError('Duplicate clip')
        boxes[name] = Box(lo, hi)
    return list(boxes), boxes


def alternatives(source: dict, names: list[str]) -> dict:
    """Recheck each chamber and its four attached mouths before local selection."""
    graph = source['partition']
    x, y, z = [list(map(F, a)) for a in graph['axes_nm']]
    families: dict[str, dict] = {'all': {}, 'four': {}, 'qualified': {}}
    for entry in source['combinations']:
        ids = entry['candidates']
        candidates = {
            a: source['candidates'][a][i]
            for a, i in zip(source['arm_order'], ids, strict=True)
        }
        d = {a: F(c['station_nm']) for a, c in candidates.items()}
        bounds = [
            (x.index(-d['west']), x.index(d['east'])),
            (y.index(-d['south']), y.index(d['north'])),
            (0, len(z) - 1),
        ]
        cut = _chamber_cut(graph, bounds, DIRECTIONS)
        if not cut['valid'] or dict(candidates=ids, **cut) != entry:
            raise ValueError('A registered attachment changed')
        part = {'chamber': [names[i] for i in cut['interior']]}
        for arm in cut['attachments']:
            (mouth,) = arm['mouths']
            part[mouth] = [names[i] for i in arm['nodes']]
        key = ''.join(
            f'{a[0].upper()}{i + 1}'
            for a, i in zip(source['arm_order'], ids, strict=True)
        )
        families['all'][key] = part
        primary = d['west'] == d['south'] == F(1, 4) and {d['east'], d['north']} <= {
            F(1, 4),
            F(1, 2),
        }
        if primary:
            families['four'][key] = part
        passed = all(c['qualified'] for c in candidates.values())
        if passed != (ids in source['qualified']):
            raise ValueError('Local tests and saved combinations disagree')
        if primary and passed:
            families['qualified'][key] = part
    return families


def _single(source, names):
    graph = source['partition']
    if (
        source['station_nm'] != '0'
        or graph['edges'] != [[0, 1, 0, 1]]
        or names != ['left', 'right']
    ):
        raise ValueError('Expected one axial separator')
    for row in (graph['anchors'], source['after_cut'], source['covered_cut_locations']):
        if (
            row['left'] != row['west_mouth']
            or row['right'] != row['east_mouth']
            or row['left'] == row['right']
        ):
            raise ValueError('Changed tube mouth assignment')
    return {'single': {'zero': {'west': ['left'], 'east': ['right']}}}


def _contraction(model, graph, partition, boxes):
    # These particular section planes follow tetrahedral faces. Never use a
    # witness or a majority to assign a carrier straddling an arbitrary plane.
    coords = {atom.source_id: atom.center for atom in model.atoms}
    owner = {}
    for cell in graph['cells']:
        if not cell['region_ids']:
            continue
        vertices = [coords[i] for i in cell['atom_indices']]
        matches = [
            name
            for name, box in boxes.items()
            if all(contains(box, p) for p in vertices)
        ]
        if len(matches) != 1:
            raise ValueError('Carrier requires explicit clipping at a section')
        for i in cell['region_ids']:
            if i in owner:
                raise ValueError('Duplicate regional assignment')
            owner[i] = matches[0]
    (component,) = graph['components']
    adj, ocean = _crossing_kernel(graph, component)
    if owner.keys() != adj.keys():
        raise ValueError('Incomplete regional assignment')
    members = {k: sorted(i for i, v in owner.items() if v == k) for k in boxes}
    if any(len(_partition(adj, ids)) != 1 for ids in members.values()):
        raise ValueError('A full clip must have one connected interior')
    names = list(boxes)
    expected = {tuple(sorted((names[i], names[j]))) for i, j, *_ in partition['edges']}
    links = {
        tuple(sorted((owner[i], owner[j])))
        for i in adj
        for j in adj[i]
        if owner[i] != owner[j]
    }
    if links != expected:
        raise ValueError('DFN links differ from the refined partition')
    mouths = {}
    for mouth, ids in ocean.items():
        (clip,) = {owner[i] for i in ids}
        (arm,) = [
            k.removesuffix('_mouth')
            for k, i in partition['anchors'].items()
            if k.endswith('_mouth') and names[i] == clip
        ]
        mouths[arm] = mouth
    if len(mouths) != len(ocean) or len(ocean) != len(partition['hull_faces']):
        raise ValueError('Missing or duplicated exterior opening')
    return members, mouths


def _mesh(model, graph, key, partition, boxes, volumes, archive=None):
    members, mouths = _contraction(model, graph, partition, boxes)
    if archive is None:
        whole, nodes = regional_volumes(model, graph)
    else:
        if archive['key'] != key:
            raise ValueError('Archived node volumes belong to a different mesh')
        whole = _interval(archive['whole_nm3'])
        nodes = {int(i): _interval(v) for i, v in archive['nodes_nm3'].items()}
    if (
        sorted(nodes) != sorted(i for group in members.values() for i in group)
        or any(v.lower <= 0 for v in nodes.values())
        or not agree(_sum(nodes.values()), whole)
    ):
        raise ArithmeticError('Incomplete or unresolved wet volume')
    sums = {k: _sum(nodes[i] for i in ids) for k, ids in members.items()}
    if not all(agree(sums[k], v) for k, v in volumes.items()) or not agree(
        whole, _sum(volumes.values())
    ):
        raise ArithmeticError('Refined and native free volumes differ')
    return dict(
        model_sha256=model.digest,
        key=key,
        members=members,
        mouths=mouths,
        nodes_nm3={str(i): _record(v) for i, v in nodes.items()},
        clips_nm3={k: _record(v) for k, v in sums.items()},
        whole_nm3=_record(whole),
    )


@attributed('dfnd', route='benchlab')
def measure(variant: str) -> dict:
    """Compare every physical clip with its connected strict DFN support."""
    source = inputs(variant)
    partition = source['partition']
    names, boxes = clips(partition)
    if variant == 'tube':
        model = reference_model(55 / 256)
        choices = _single(source, names)
    else:
        model = reserve(tighter_north=variant == 'tight')
        if source['model_sha256'] != model.digest:
            raise ValueError('Changed chamber geometry')
        choices = alternatives(source, names)
    proofs = {
        name: _measure(_clipped(model, box), {}, BUDGET) for name, box in boxes.items()
    }
    if any(p['regions'] != 1 for p in proofs.values()):
        raise ArithmeticError('Disconnected or empty clip')
    volumes = {k: _interval(p['volume_nm3']) for k, p in proofs.items()}
    families = {k: summarize(volumes, cuts) for k, cuts in choices.items()}
    meshes = {}
    if variant == 'tight':
        prior = _read(CASE / 'branch_support_v1.json.gz', SUPPORT)
        hull = prior['hull']
        for name in ['original', *branch_mesh.spec()['single_insertions']]:
            mesh, graph, walk = branch_support.receive(name)
            meshes[name] = _mesh(
                mesh,
                graph,
                walk['open_result_key'],
                partition,
                boxes,
                volumes,
                prior['cases'][name],
            )
    else:
        data = native_data(model, backend='python')
        meshes['original'] = _mesh(
            model,
            data.dfn.region_graph,
            data.dfn.parameters['result_key'],
            partition,
            boxes,
            volumes,
        )
        hull = _measure(model, {}, BUDGET)
    if (
        meshes['original']['key'] != partition['result_key']
        or meshes['original']['model_sha256'] != model.digest
        or hull['model_sha256'] != model.digest
        or hull['regions'] != 1
        or hull['openings'] != len(partition['hull_faces'])
        or not agree(_interval(hull['volume_nm3']), _sum(volumes.values()))
        or any(
            not agree(_interval(row['whole_nm3']), _interval(hull['volume_nm3']))
            for row in meshes.values()
        )
    ):
        raise ArithmeticError('Hull check failed')
    return dict(
        probe_nm=str(model.probe),
        source_sha256=SOURCES[variant],
        boxes_nm={
            k: [list(map(str, b.lower)), list(map(str, b.upper))]
            for k, b in boxes.items()
        },
        clips=proofs,
        hull=hull,
        families=families,
        meshes=meshes,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    _write(
        args.output,
        dict(
            schema='topomt.benchlab.cut-membership/1',
            protocol_sha256=PROTOCOL,
            support_sha256=SUPPORT,
            cases={k: measure(k) for k in SOURCES},
        ),
    )
