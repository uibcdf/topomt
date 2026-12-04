"""Measure strict DFND on a reproducible crambin series and a Delaunay flip."""

import argparse
import json
from collections import Counter
from contextlib import contextmanager, nullcontext
from functools import wraps
from hashlib import sha256
from pathlib import Path
from resource import RUSAGE_SELF, getrusage
from tempfile import TemporaryDirectory
from time import perf_counter
from unittest.mock import patch

import molsysmt as msm
import numpy as np

import topomt as tpm
from devtools.benchlab import protein_shared_faces as proteins
from devtools.benchlab.check_shared_faces import reference_partition
from devtools.benchlab.frame_preparation import fingerprints
from devtools.benchlab.rust_clipping import native_clipping
from topomt import pyunitwizard as puw
from topomt.dfnd import graph, region_graph, synthetic
from topomt.dfnd.lineage import assign_tracks, match_results

PROBE = puw.quantity(1.4, 'angstroms')
QUERY = dict(
    method='dfnd',
    connectivity_policy='shared_faces',
    probe_radius=PROBE,
    backend='python',
)
FRAME_COUNT = 8
DISPLACEMENT_NM = 2**-10


def coordinates(system):
    return puw.get_value(msm.get(system, coordinates=True), to_unit='nm')


def series(template, frames):
    """Build one MolSysMT topology with all coordinates and distinct source IDs."""
    result = msm.copy(template)
    frame = msm.copy(template)
    msm.set(result, coordinates=puw.quantity(frames[:1], 'nm'))
    for xyz in frames[1:]:
        msm.set(frame, coordinates=puw.quantity(xyz[None], 'nm'))
        msm.append_structures(result, frame, in_place=True)
    msm.set(result, structure_id=[str(i + 10) for i in range(len(frames))])
    return result


def _crambin():
    with TemporaryDirectory() as directory:
        pdb, digest, selection, atoms = proteins._pinned_pdb('1crn', directory)
        source = msm.convert(str(pdb), to_form='molsysmt.MolSys')
    base = coordinates(source)[0]
    # A dyadic displacement of fixed atom-index-dependent direction. The
    # sequence is a coordinate perturbation with no simulated clock.
    directions = (np.arange(len(base))[:, None] * [5, 7, 11] + [1, 3, 9]) % 17 - 8
    offsets = np.arange(FRAME_COUNT)[:, None, None] * (DISPLACEMENT_NM / 8)
    frames = base + offsets * directions
    trajectory = series(source, frames)
    if not np.array_equal(coordinates(trajectory), frames):
        raise ValueError('MolSysMT receiving changed the generated coordinates')
    return trajectory, digest, selection, atoms


class AtomInventory:
    """Reuse only a fixed selection and radii in this single-process benchmark."""

    def __init__(self, system, selection):
        start = perf_counter()
        self.selection = selection
        frame = msm.convert(system, to_form='molsysmt.MolSys', structure_indices=0)
        self.indices = graph.DelaunayFlowNetwork._select_atoms(
            frame, selection, 'exclude'
        )
        self.radii = msm.physchem.get_atomic_radius(
            frame,
            element='atom',
            selection=self.indices,
            definition='vdw',
            syntax='MolSysMT',
        )
        self.seconds = perf_counter() - start
        self.selected_calls = self.radius_calls = 0

    @contextmanager
    def receive(self):
        """Temporarily substitute the two measured receipt operations."""
        # Scope the radius substitution to the actual selected molecular frame.
        # Calls outside this specific receipt keep their original operation.
        network = graph.DelaunayFlowNetwork
        original_select = network._select_atoms
        original_radii = msm.physchem.get_atomic_radius
        selected_frame = None

        def select(topo, selection, hydrogen_policy):
            nonlocal selected_frame
            if hydrogen_policy == 'exclude' and np.array_equal(
                selection, self.selection
            ):
                selected_frame = topo
                self.selected_calls += 1
                return self.indices
            return original_select(topo, selection, hydrogen_policy)

        expected_radius_options = dict(
            element='atom', selection=self.indices, definition='vdw', syntax='MolSysMT'
        )

        def radii(*args, **options):
            if (
                len(args) == 1
                and args[0] is selected_frame
                and options.get('selection') is self.indices
                and options == expected_radius_options
            ):
                self.radius_calls += 1
                return self.radii
            return original_radii(*args, **options)

        with (
            patch.object(network, '_select_atoms', staticmethod(select)),
            patch.object(msm.physchem, 'get_atomic_radius', radii),
        ):
            yield


@contextmanager
def _timed_stages():
    durations = Counter()

    def timed(owner, name, key):
        method = getattr(owner, name)

        @wraps(method)
        def call(*args, **kwargs):
            start = perf_counter()
            try:
                return method(*args, **kwargs)
            finally:
                durations[key] += perf_counter() - start

        return patch.object(owner, name, call)

    net = graph.DelaunayFlowNetwork
    with (
        timed(net, '__init__', 'substrate'),
        timed(net, '_initialize_geometry', 'geometry'),
        timed(graph.DelaunayMesh, '__init__', 'delaunay_mesh'),
        timed(graph, 'tetrahedron_residence_radius_batch', 'local_residence'),
        timed(net, 'get_topography', 'raw_query'),
        timed(region_graph, 'build_region_graph', 'strict_graph'),
    ):
        yield durations


def _carriers(network):
    return sorted(
        tuple(sorted(map(int, row)))
        for row in network.atom_indices_map[network.tetra_atoms]
    )


def frame_record(topo):
    """Fingerprint the actual network, public graph and recoverable frame."""
    saved = topo.input_context.recover_molecular_system()
    network = topo.dfnd.network
    raw = topo.dfnd.dfn.region_graph
    return dict(
        fingerprints=fingerprints(topo),
        context=dict(
            frame=topo.input_context.structure_index,
            structure_ids=list(msm.get(saved, structure_id=True)),
            coordinates_nm_sha256=sha256(coordinates(saved).tobytes()).hexdigest(),
        ),
        carriers_sha256=proteins._digest(_carriers(network)),
        atoms=len(network.atom_indices_map),
        finite_regions=len(raw['components']),
        openings=len(raw['openings']),
        local_regions=len(raw['nodes']),
        dry_cells=sum(
            len(bank.raw_record['tetrahedron_indices'])
            for bank in topo.dfnd.dfn.components.dry
        ),
        cells_by_rule=dict(Counter(c['rule'] for c in raw['cells'])),
    )


def _measure(trajectory, selection, inventory):
    elapsed, frames, components, changes = [], [], [], []
    preceding = None
    with (
        inventory.receive() if inventory else nullcontext(),
        _timed_stages() as stages,
    ):
        for i in range(FRAME_COUNT):
            stages.clear()
            start = perf_counter()
            topo = tpm.get_topography(
                trajectory, structure_indices=i, selection=selection, **QUERY
            )
            total = perf_counter() - start
            elapsed.append(
                dict(
                    total=round(total, 6),
                    receiving=round(stages['substrate'] - stages['geometry'], 6),
                    geometry=round(stages['geometry'], 6),
                    delaunay_mesh=round(stages['delaunay_mesh'], 6),
                    local_residence=round(stages['local_residence'], 6),
                    strict_graph=round(stages['strict_graph'], 6),
                    raw_assembly=round(stages['raw_query'] - stages['strict_graph'], 6),
                    dispatch_and_public=round(
                        total - stages['substrate'] - stages['raw_query'], 6
                    ),
                )
            )
            carriers = set(_carriers(topo.dfnd.network))
            if preceding is not None:
                changes.append(
                    dict(
                        added=len(carriers - preceding),
                        removed=len(preceding - carriers),
                    )
                )
            preceding = carriers
            frames.append(frame_record(topo))
            components.append(topo.dfnd.raw['wet_components'])
            del topo
    return dict(
        frames=frames,
        elapsed_seconds=elapsed,
        changed_carriers=changes,
        lineage_events=dict(
            Counter(event['type'] for event in assign_tracks(components)['events'])
        ),
    )


def run(library=None, workers=1, *, prepared_first=False):
    """Compare both receiving paths through the same public query and frame series."""
    if workers < 1 or (workers > 1 and library is None):
        raise ValueError(
            'Choose a positive worker count and a native library for multiple workers'
        )
    trajectory, source, selection, atoms = _crambin()
    inventory = AtomInventory(trajectory, selection)
    order = ('prepared', 'full') if prepared_first else ('full', 'prepared')
    with native_clipping(library, workers=workers) if library else nullcontext():
        observed = {
            mode: _measure(
                trajectory, selection, inventory if mode == 'prepared' else None
            )
            for mode in order
        }
    full, prepared = observed['full'], observed['prepared']
    for field in ('frames', 'changed_carriers', 'lineage_events'):
        if full[field] != prepared[field]:
            raise ValueError(f'Prepared receiving changed {field}')
    if inventory.selected_calls != FRAME_COUNT or inventory.radius_calls != FRAME_COUNT:
        raise ValueError('The prepared route did not reuse all selections and radii')
    if any(frame['atoms'] != atoms for frame in full['frames']):
        raise ValueError('The frame series changed the selected atom inventory')
    return dict(
        input_sha256=source,
        frame_coordinates_nm_sha256=sha256(
            coordinates(trajectory).tobytes()
        ).hexdigest(),
        frame_count=FRAME_COUNT,
        displacement_step_nm=DISPLACEMENT_NM,
        engine='rust' if library else 'python',
        workers=workers,
        execution_order=order,
        inventory_seconds=round(inventory.seconds, 6),
        peak_rss_kib=getrusage(RUSAGE_SELF).ru_maxrss,
        **full,
        prepared_elapsed_seconds=prepared['elapsed_seconds'],
    )


def flip_systems():
    """Use a triangular bipyramid with the apices on either side of cosphericity."""
    return [
        synthetic.SyntheticSystem(
            [(5, 0, 0), (0, 5, 0), (-4, -3, 0), (0, 0, z), (0, 0, -z)],
            np.full(5, synthetic.ARGON_VDW_RADIUS),
        ).to_molsysmt()
        for z in (4.875, 5.125)
    ]


def flip_control():
    """Check each whole-hull partition independently, then trace the lineage."""
    frames, components = [], []
    for system in flip_systems():
        topo = tpm.get_topography(system, **QUERY)
        digest = sha256(coordinates(system).tobytes()).hexdigest()
        regions = topo.dfnd.raw['wet_components']
        (region,) = regions
        frames.append(
            dict(
                coordinates_nm_sha256=digest,
                carriers=[list(row) for row in _carriers(topo.dfnd.network)],
                support_key=region['support_key'],
                reference=reference_partition(topo, digest),
            )
        )
        components.append(regions)
    tracks = assign_tracks(components)
    return dict(
        frames=frames,
        matches=match_results(*components),
        track_ids=[
            tracks['track_of'][i, regions[0]['component_key']]
            for i, regions in enumerate(components)
        ],
        events=tracks['events'],
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rust-library', type=Path)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--prepared-first', action='store_true')
    parser.add_argument('--flip-control', action='store_true')
    parser.add_argument(
        '--check', type=Path, help='compare with the JSON output of a previous run'
    )
    args = parser.parse_args()
    result = (
        flip_control()
        if args.flip_control
        else run(args.rust_library, args.workers, prepared_first=args.prepared_first)
    )
    if args.check:
        expected = json.loads(args.check.read_text())
        key = 'flip' if args.flip_control else 'crambin'
        expected = expected.get(key, expected)
        fields = (
            ('frames', 'matches', 'track_ids', 'events')
            if args.flip_control
            else (
                'input_sha256',
                'frame_coordinates_nm_sha256',
                'frames',
                'changed_carriers',
                'lineage_events',
            )
        )
        for field in fields:
            if result[field] != expected[field]:
                raise ValueError(f'Replay changed {field}')
    print(json.dumps(result, sort_keys=True))
