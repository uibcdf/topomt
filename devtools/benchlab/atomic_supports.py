"""Replay exact per-atom support geometry and cell-planning searches on a protein."""

import argparse
import json
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from unittest.mock import patch

import topomt as tpm
from devtools.benchlab import frame_preparation as public
from devtools.benchlab import protein_shared_faces as proteins
from devtools.benchlab.rust_clipping import _load_extension, native_clipping
from topomt import pyunitwizard as puw
from topomt.dfnd.core._homogeneous import homogeneous
from topomt.dfnd.core.probe_regions import ProbeAtlas


def _bytes(value):
    return json.dumps(value, separators=(',', ':')).encode()


def geometry_record(entries):
    """Fingerprint both the native numbering and exact coordinates per owner."""
    raw, geometry = sha256(), sha256()
    count = owners = incidences = 0
    for key, support in entries:
        ids, (points, cells, labels) = support.geometry()
        witnesses = support.witnesses()
        raw.update(_bytes([key, ids, points, cells, labels, witnesses]) + b'\n')
        by_owner = [
            [i, [points[j] for j in cell]] for i, cell in zip(ids, cells, strict=True)
        ]
        components = [(points[j], points[w]) for j, w in labels]
        geometry.update(_bytes([key, by_owner, components, witnesses]) + b'\n')
        count += 1
        owners += len(ids)
        incidences += sum(map(len, cells))
    return dict(
        constructed=count,
        owners=owners,
        vertex_incidences=incidences,
        raw_sha256=raw.hexdigest(),
        geometry_sha256=geometry.hexdigest(),
    )


def _observe(case, library):
    keys, seconds, requests = defaultdict(list), defaultdict(float), []
    with TemporaryDirectory() as directory, native_clipping(library):
        pdb, source, selection, _ = proteins._pinned_pdb(case, directory)
        original_build, original_search = (
            ProbeAtlas._build,
            ProbeAtlas._lower_power_sites,
        )
        frame = None

        def build(atlas, ids):
            nonlocal frame
            frame = atlas
            tick = perf_counter()
            support = original_build(atlas, ids)
            seconds[len(ids)] += perf_counter() - tick
            keys[len(ids)].append(ids)
            return support

        def search(atlas, point, vertex):
            requests.append((homogeneous(point), vertex))
            return original_search(atlas, point, vertex)

        with (
            patch.object(ProbeAtlas, '_build', build),
            patch.object(ProbeAtlas, '_lower_power_sites', search),
        ):
            result = tpm.get_topography(
                str(pdb),
                selection=selection,
                method='dfnd',
                backend='python',
                probe_radius=puw.quantity(1.4, 'angstroms'),
                connectivity_policy='shared_faces',
            )
        previous = (
            proteins.ROOT
            / 'devguide/DFND/corrections/frame_preparation_2026_12_03.json'
        )
        public.check_record(
            dict(
                case=case,
                input_sha256=source,
                policy='shared_faces',
                intrusion_policy='flag_only',
                fingerprints=public.fingerprints(result),
            ),
            json.loads(previous.read_text())['cases'],
        )
    if frame is None:
        raise ValueError('The pinned protein produced no atomic supports')
    return source, frame, keys, seconds, requests


def _direct(frame, keys, repeats):
    times, reference = [], None
    for _ in range(repeats):
        elapsed = 0.0

        def entries():
            nonlocal elapsed
            for start in range(0, len(keys), 32):
                batch = keys[start : start + 32]
                tick = perf_counter()
                built = frame.build(batch)
                elapsed += perf_counter() - tick
                yield from zip(batch, built, strict=True)

        observed = geometry_record(entries())
        if reference is not None and observed != reference:
            raise ValueError('Repeated construction changed the exact support geometry')
        reference = observed
        times.append(round(elapsed, 6))
    return reference, times


def _sites(atlas, requests, library):
    # Independent full scan of squared distances in homogeneous numerator units.
    expected = []
    for q, vertex in requests:
        den = q[3]

        def power(i):
            return (
                sum((q[d] - den * atlas.xyz[i][d]) ** 2 for d in range(3))
                - den * den * atlas.weights[i]
            )

        threshold = power(vertex)
        expected.append([i for i in atlas.sites if power(i) < threshold])
    with native_clipping(library):
        for (q, vertex), lower in zip(requests, expected, strict=True):
            point = tuple(Fraction(x, q[3]) for x in q[:3])
            if list(atlas._lower_power_sites(point, vertex)) != lower:
                raise ValueError(
                    'Lower-power sites differ from the full squared-distance scan'
                )
    return dict(
        requests=len(requests),
        lower_sites=sum(map(len, expected)),
        request_sha256=sha256(json.dumps(requests).encode()).hexdigest(),
        ordered_lists_sha256=sha256(_bytes(expected)).hexdigest(),
    )


def run(case, library, repeats=1):
    if repeats < 1:
        raise ValueError('Choose a positive repetition count')
    source, atlas, keys, seconds, requests = _observe(case, library)
    frame = _load_extension(library).AtomFrame(
        [
            (*point, weight)
            for point, weight in zip(atlas.xyz, atlas.weights, strict=True)
        ],
        atlas.sites,
    )
    supports, direct_seconds = {}, {}
    for corner_count, ids in sorted(keys.items()):
        retained = [
            key for key in ids if corner_count == 4 or not atlas._boundary_covered(key)
        ]
        supports[str(corner_count)], direct_seconds[str(corner_count)] = _direct(
            frame, retained, repeats
        )
    return dict(
        reference=dict(
            input_sha256=source,
            supports=supports,
            lower_power=_sites(atlas, requests, library),
        ),
        query_support_seconds=dict(seconds),
        direct_seconds=direct_seconds,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=proteins.CASES)
    parser.add_argument('--rust-library', type=Path, required=True)
    parser.add_argument('--repeats', type=int, default=1)
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()
    result = run(args.case, args.rust_library, args.repeats)
    if args.check:
        evidence = (
            proteins.ROOT / 'devguide/DFND/corrections/atomic_supports_2026_12_03.json'
        )
        expected = json.loads(evidence.read_text())['systems'][args.case]['reference']
        for field, value in expected.items():
            if result['reference'][field] != value:
                raise ValueError(f'{args.case} differs from the recorded {field}')
    print(json.dumps(result, sort_keys=True))
