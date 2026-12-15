"""Replay selected curves in both directions on the original strict graphs."""

import argparse
from fractions import Fraction as F
from pathlib import Path
from time import process_time

from devtools.benchlab import corridor_path as route
from devtools.benchlab import helical_clipped as clipped
from devtools.benchlab import helical_study as study
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.centering_study import _path
from devtools.benchlab.geometric_votes import _write
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from devtools.reference_validator.verify.polytope import _evaluate
from topomt._ackredit import attributed
from topomt.dfnd._anchor import _containing_cells, _incident_patch, _local_region
from topomt.dfnd.data import DFNDData

CLIPPED = 'e5fc6750961629538173235ea50b05d01cdbeb7404422924b71c2204c96e889f'


def archive() -> dict:
    """Bind clipped results to the preceding search and follow-up protocol."""
    result = _read(study.CASE / 'clipped_v1.json.gz', CLIPPED)
    if (
        result['protocol_sha256'] != clipped.PROTOCOL
        or result['parents'] != clipped.PARENTS
    ):
        raise ValueError('Changed clipped inputs')
    return result


def inward(model: Model, path: list, divisor: int) -> dict:
    """Test a fractional displacement of intermediate hull stations toward the mean."""
    if divisor <= 1:
        raise ValueError('Expected a proper fraction of the displacement')
    sites = study.paths.Sites(model)
    mean = point(
        [sum(a.center[i] for a in model.atoms) / len(model.atoms) for i in range(3)]
    )
    moved = []
    trial = list(path)
    for i, p in enumerate(path[1:-1], 1):
        if any(_evaluate(h, p) == 0 for h in sites.planes):
            moved.append(i)
            trial[i] = point(
                [a + (b - a) / divisor for a, b in zip(p, mean, strict=True)]
            )
        if not all(_evaluate(h, trial[i]) < 0 for h in sites.planes):
            raise ValueError('Intermediate station is not strictly inside the hull')
    return dict(moved=moved, metrics=sites.measure(trial))


class _Index:
    """Filter whole carriers by closed boxes without dropping shared edges."""

    def __init__(self, data):
        self.data = data
        self.graph = data.dfn.region_graph
        self.atlas = route._probe_atlas(
            data.network, data.dfn.query.probe_radius, 'python'
        )
        records = {r['tetrahedron_id']: r['region_ids'] for r in self.graph['cells']}
        self.groups = {}
        self.boxes = []
        for i, row in enumerate(data.network.tetra_atoms):
            atoms = tuple(sorted(map(int, row)))
            axes = list(zip(*(self.atlas.xyz[j] for j in atoms)))
            self.boxes.append((atoms, [(min(v), max(v)) for v in axes]))
            self.groups[atoms] = records[i]

    def location(self, rows, p):
        atlas, graph = self.atlas, self.graph
        q = tuple(x * atlas.scale for x in p)
        nodes = []
        patches = set()
        for _, atoms, faces in _containing_cells(atlas, rows, q):
            rid = _local_region(atlas, atoms, q, graph['nodes'], self.groups[atoms])
            if rid is None:
                raise ValueError('Missing free region')
            nodes.append(rid)
            for face in faces:
                pid = _incident_patch(
                    atlas, q, face, self.data.network.atom_indices_map, graph, rid
                )
                if pid is None:
                    raise ValueError('Missing free patch')
                patches.add(pid)
        if not nodes:
            raise ValueError('No incident carrier')
        position = dict(region_ids=sorted(nodes), patch_ids=sorted(patches))
        route._incidence(graph, position)
        return position

    def segment(self, a, b):
        bounds = [
            (min(x, y) * self.atlas.scale, max(x, y) * self.atlas.scale)
            for x, y in zip(a, b)
        ]
        rows = [
            atoms
            for atoms, box in self.boxes
            if all(lo <= v and u <= hi for (lo, hi), (u, v) in zip(box, bounds))
        ]
        return route._trace_segment(
            self.data, self.atlas, lambda p: self.location(rows, p), a, b, mesh=rows
        )


@attributed('dfnd', route='benchlab', retain=False)
def passage(
    model: Model, data: DFNDData, path: list, *, enclosed_cycle: bool = False
) -> dict:
    """Check strict all-atom clearance and both directions of the passage."""
    route._check_model(data, model)
    if len(path) < 2 or any(
        a == b or not segment_is_free(model, a, b) for a, b in zip(path, path[1:])
    ):
        raise ValueError('Blocked or degenerate path')
    index = _Index(data)
    segments: list[list[dict]] = []
    for a, b in zip(path, path[1:]):
        forward = index.segment(a, b)
        backward = index.segment(b, a)
        if backward != [
            dict(hit, t=[str(1 - F(x)) for x in reversed(hit['t'])])
            for hit in reversed(forward)
        ]:
            raise ArithmeticError('Different reverse incidence')
        if segments and any(
            segments[-1][-1][k] != forward[0][k] for k in ('regions', 'patches')
        ):
            raise ArithmeticError('Adjacent segments disagree')
        segments.append(forward)
    (owner,) = {
        index.graph['nodes'][i]['component_id']
        for segment in segments
        for hit in segment
        for i in hit['regions']
    }
    openings = [
        route._opening(index.graph, dict(patch_ids=hit['patches']))
        for hit in (segments[0][0], segments[-1][-1])
    ]
    if enclosed_cycle:
        if (
            len(path) < 4
            or path[0] != path[-1]
            or any(
                segments[0][0][k] != segments[-1][-1][k] for k in ('regions', 'patches')
            )
        ):
            raise ValueError('Expected a closed passage')
        (component,) = [c for c in index.graph['components'] if c['id'] == owner]
        if component['opening_ids'] or openings != [None, None]:
            raise ValueError('Expected an enclosed component')
        openings = []
    elif None in openings or len(set(openings)) != 2:
        raise ValueError('Expected two openings')
    return dict(component=owner, openings=openings, segments=segments)


def _check_profile(receipt, label, profile, record):
    prior = clipped.source(label)
    model = study.model_for(receipt, profile)
    topo = study.catalog.run(study.NAME, profile['probe_angstroms'], backend='python')
    data = getattr(topo, 'dfnd')
    if (
        data.dfn.parameters['result_key'] != record['key']
        or model.digest != record['model_sha256']
    ):
        raise ValueError('Changed graph or model')
    trials = record['automatic']['trials']
    original = prior['automatic']['trials']
    rows = {name: t['metrics'] for name, t in trials.items()}
    rows['unclipped_length'] = original['length']['metrics']
    rows['reference'] = prior['reference'][study.CHECKED]
    if prior['reference']['helical_route']['clear']:
        rows['nominal'] = prior['reference']['helical_route']
    receipts: dict[str, dict] = {}
    for name, metrics in rows.items():
        path = _path(metrics)
        match = next((k for k in receipts if rows[k] == metrics), None)
        if match is not None:
            receipts[name] = dict(same_as=match)
            continue
        received = passage(model, data, path)
        if (
            received['openings'] != [m['opening'] for m in prior['mouths']]
            or received['component'] != prior['mouths'][0]['component']
        ):
            raise ArithmeticError('Different terminals or component')
        receipts[name] = received
        print(label, name, len(path) - 1, round(process_time(), 2), flush=True)
    return receipts


@attributed('dfnd', route='benchlab')
def replay() -> dict:
    """Trace the unique automatic and clear reference paths at both probes."""
    reference = study.receipt()
    results = archive()['profiles']
    return dict(
        schema='topomt.benchlab.helical-receiving/1',
        source_sha256=CLIPPED,
        profiles={
            label: _check_profile(reference, label, profile, results[label])
            for label, profile in zip(
                clipped.PARENTS, reference['profiles'], strict=True
            )
        },
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, replay())
