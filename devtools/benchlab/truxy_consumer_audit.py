"""Profile the archived 5CNA batch in a verified, isolated review tree.

Run beside the two pinned receiving drivers as described in the T-Ruxy audit.
The clocks are inclusive. In particular, a support build can occur inside
either a cell partition or a point lookup. Keep the scopes separate.
"""

import json
from collections import Counter, defaultdict
from contextlib import ExitStack
from functools import wraps
from hashlib import sha256
from importlib import import_module
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

REPORTS = '6ac0921434b7c293ff1ea9b62f8635bd502b88f273ab1019eb2bf41890d44baf'
DRIVERS = {
    'capture5': '1e7c75705db2f1bd2bebd0a0d9dc01d0a2ab3a24906dcf54b896470b07fb8d05',
    'final5': '3bca44119f8021b961643408a2a690b917270e058f4ceb0c3231682d7cff83d5',
}


class _Meter:
    def __init__(self):
        self.prior: set[tuple[int, ...]] | None = None
        self.rules: dict[tuple[int, ...], str] = {}
        self.reset()

    def compare(self, prior, rules):
        self.prior = prior.built
        self.rules = rules

    def reset(self):
        self.built: set[tuple[int, ...]] = set()
        self.seconds: defaultdict[str, float] = defaultdict(float)
        self.calls: Counter[str] = Counter()
        self.counts: Counter[str] = Counter()

    def timed(self, fn, key):
        @wraps(fn)
        def call(*args, **kwargs):
            start = perf_counter()
            result = fn(*args, **kwargs)
            elapsed = perf_counter() - start
            self.seconds[key] += elapsed
            self.calls[key] += 1
            if key == '_local_region':
                self.counts[f'regions_{len(args[-1])}'] += 1
            elif key == 'candidates' and result is not None:
                self.counts['candidate_cells'] += len(result)
            elif key == '_build':
                ids = tuple(args[1])
                self.built.add(ids)
                self.counts[f'support_{len(ids)}'] += 1
                self.seconds[f'support_{len(ids)}'] += elapsed
                if self.prior is not None:
                    if len(ids) == 2:
                        rule = 'edge'
                    elif len(ids) == 3:
                        rule = 'face'
                    else:
                        rule = self.rules[ids]
                    group = ('seen_' if ids in self.prior else 'new_') + rule
                    self.calls[group] += 1
                    self.seconds[group] += elapsed
            elif key == '_center_numerators':
                # Magnitude of the returned integers, before Fraction reduction.
                xyz, den = result
                bits = max(x.bit_length() for x in (*xyz, den))
                if bits <= 127:
                    self.counts['center_le127'] += 1
                elif bits <= 255:
                    self.counts['center_le255'] += 1
                else:
                    self.counts['center_wider'] += 1
            elif key == 'region_plan':
                self.counts[result[0]] += 1
                self.seconds[result[0]] += elapsed
            elif key == '_prepare_fit':
                return self.timed(result, 'fit')
            elif key == '_prepared_locator':
                return self.timed(result, 'attributed_locator')
            return result

        return call

    def stream(self, fn, key):
        @wraps(fn)
        def call(*args, **kwargs):
            rows = iter(fn(*args, **kwargs))
            advance = self.timed(rows.__next__, key)
            while True:
                try:
                    row = advance()
                except StopIteration:
                    return
                yield row

        return call

    def bind(self, stack, owner, names):
        for name in names.split():
            wrap = self.stream if name == '_cell_partitions' else self.timed
            stack.enter_context(
                patch.object(owner, name, wrap(getattr(owner, name), name))
            )

    def record(self):
        return dict(
            seconds=dict(self.seconds), calls=dict(self.calls), counts=dict(self.counts)
        )


def _check(row):
    if row['proofs']['reports'] != REPORTS or (
        row['n'],
        row['unique'],
        row['incidences'],
        row['patches'],
    ) != (153, 137, 272, 199):
        raise ValueError(
            'Different reports or incidence counts from the public control'
        )


def _profile(capture, final):
    from topomt import delaunay_mesh
    from topomt.dfnd import graph, region_graph
    from topomt.dfnd.core import _native_clipping as native

    records = []
    meter = _Meter()

    def measure(topo, points, cut):
        query = _Meter()
        data = topo.dfnd
        tetrahedra = data.network.tetra_atoms
        rules = {
            tuple(sorted(map(int, tetrahedra[row['tetrahedron_id']]))): row['rule']
            for row in data.dfn.region_graph['cells']
            if len(row['region_ids']) > 1
        }
        query.compare(meter, rules)
        records.append(
            dict(
                phase='carriers',
                split_rules=dict(Counter(rules.values())),
                dry_adjacency=data.dfn.query.dry_adjacency,
            )
        )

        def accept(**row):
            _check(row)
            records.append(dict(**row, profile=query.record()))
            query.reset()

        with ExitStack() as calls:
            query.bind(
                calls,
                capture.anchor,
                '_locate_anchor _supports_hull _local_region _incident_patch _probe_atlas _coordinates_nm',
            )
            query.bind(calls, capture.anchor._TetrahedronBoxes, 'candidates')
            query.bind(calls, native, '_new_atom_frame')
            query.bind(calls, native._NativeProbeAtlas, '_fit_power_sign _build')
            query.bind(calls, native._AtomicSupport, 'locate')
            query.bind(
                calls,
                capture.access,
                '_prepare_fit _mesh_key _checked_parents _crossing_kernel _prepared_locator',
            )
            # Consume only the generator used by list() at this boundary.
            original = capture.anchor._containing_cells

            def incident(*args, **kwargs):
                return list(original(*args, **kwargs))

            calls.enter_context(
                patch.object(
                    capture.anchor,
                    '_containing_cells',
                    query.timed(incident, 'incidence'),
                )
            )
            calls.enter_context(patch.object(final, 'emit', accept))
            final.trial(topo, points, cut)

    with ExitStack() as setup:
        meter.bind(setup, capture, 'prepare _topography_from_dfnd_result')
        meter.bind(
            setup,
            delaunay_mesh,
            'scientific_call _circumsphere_centers_radii _tetrahedron_condition_numbers',
        )
        meter.bind(
            setup,
            graph,
            'tetrahedron_residence_radius_batch face_gate_radius_batch '
            'tetrahedron_solvent_volume_estimate_batch _face_intrusion_flags',
        )
        meter.bind(
            setup,
            graph.DelaunayFlowNetwork,
            '_initialize_geometry _rebuild_face_table _rebuild_edge_table '
            'get_topography _build_tetrahedron_and_face_records _build_dry_components '
            '_assign_face_depths _build_dry_motifs',
        )
        meter.bind(setup, graph._DryContacts, 'collect')
        meter.bind(
            setup, region_graph, 'build_region_graph _cell_partitions boundary_faces'
        )
        meter.bind(
            setup,
            native._NativeProbeAtlas,
            'planes region_plan _center_numerators _lower_power_sites _build',
        )
        meter.bind(setup, native, '_new_atom_frame')

        def freeze(topo, points, cut):
            records.append(dict(phase='construction', profile=meter.record()))
            setup.close()
            measure(topo, points, cut)

        with patch.object(capture, 'emit', lambda **row: records.append(row)):
            capture.receive(freeze)
    if (
        len([row for row in records if row['phase'] == 'query']) != 2
        or not records[-1]['unchanged']
    ):
        raise ValueError('Incomplete audit')
    return records


def _main():
    root = Path(__file__).resolve().parent
    for name, digest in DRIVERS.items():
        if sha256((root / f'{name}.py').read_bytes()).hexdigest() != digest:
            raise ValueError(f'Unexpected review driver {name}')
    records = _profile(import_module('capture5'), import_module('final5'))
    print(
        json.dumps(
            dict(schema='topomt.truxy-consumer-audit/1', records=records),
            sort_keys=True,
            indent=2,
        )
    )


if __name__ == '__main__':
    _main()
