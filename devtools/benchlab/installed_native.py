"""Compare the installed DFND clipping backends through the public API."""

import argparse
import json
from hashlib import sha256
from pathlib import Path
from resource import RUSAGE_SELF, getrusage
from tempfile import TemporaryDirectory
from time import perf_counter

import topomt as tpm
from devtools.benchlab.frame_preparation import fingerprints
from devtools.benchlab.protein_shared_faces import CASES, _pinned_pdb
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery, available_dfnd_backends

_SYNTHETIC = ('regular_tetrahedron', 'separated_gates', 'parallel_passages')


def compare(case: str, radius: float) -> dict:
    """Require full scientific parity for both Rust worker counts."""
    if 'rust' not in available_dfnd_backends():
        raise RuntimeError('Install the companion before comparing installed backends')
    query = DFNDQuery(
        probe_radius=puw.quantity(radius, 'angstroms'),
        connectivity_policy='shared_faces',
    )
    with TemporaryDirectory() as directory:
        selection = 'all'
        if case in CASES:
            pdb, digest, selection, _ = _pinned_pdb(case, directory)
        else:
            pdb = Path(tpm.systems[case][f'{case}.pdb'])
            digest = sha256(pdb.read_bytes()).hexdigest()
        expected = None
        timings = []
        for backend, workers in (('python', 1), ('rust', 1), ('rust', 2)):
            start = perf_counter()
            topo = tpm.get_topography(
                str(pdb),
                method='dfnd',
                selection=selection,
                query=query,
                backend=backend,
                workers=workers,
            )
            timings.append(
                dict(
                    backend=backend,
                    workers=workers,
                    seconds=round(perf_counter() - start, 6),
                )
            )
            received = fingerprints(topo)
            if expected is None:
                expected = received
            elif received != expected:
                fields = sorted(
                    key for key in expected if received[key] != expected[key]
                )
                raise ValueError(
                    f'{case} differs with {workers} Rust workers in {", ".join(fields)}'
                )
        graph = topo.dfnd.dfn.region_graph
        banks = topo.dfnd.dfn.components.dry
        return dict(
            case=case,
            input_sha256=digest,
            probe_angstroms=radius,
            topology_fingerprints=expected,
            dry_tetrahedra=sum(len(bank.node_indices) for bank in banks),
            dry_edges=sum(len(bank.raw_record['dry_edges']) for bank in banks),
            regions=len(graph['components']),
            openings=len(graph['openings']),
            timings=timings,
            peak_rss_kib=getrusage(RUSAGE_SELF).ru_maxrss,
        )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=(*_SYNTHETIC, *CASES))
    parser.add_argument('--probe', type=float, default=1.4)
    args = parser.parse_args()
    print(json.dumps(compare(args.case, args.probe), sort_keys=True))
