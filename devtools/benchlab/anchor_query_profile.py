"""Measure the anchor filters inside a full public route-access profile."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from statistics import median
from time import perf_counter
from unittest.mock import patch

from devtools.benchlab.motif_qualification import _capture
from devtools.reference_validator.model import Box, Model
from topomt import pyunitwizard as puw
from topomt.dfnd import _anchor as anchor


def _fixture(size):
    half = F(size - 1, 4)
    centers = list(product((F(i, 2) - half for i in range(size)), repeat=3))
    model = Model.from_spheres(
        centers,
        [F(1, 8)] * len(centers),
        F(3, 16),
        domain=Box((-half,) * 3, (half,) * 3),
    ).with_center_hull()
    route = puw.quantity([[-half, F(1, 4), F(1, 4)], [half, F(1, 4), F(1, 4)]], 'nm')
    intervals = [(0, F(i, 32), F(i + 7, 32)) for i in range(5, 21)]
    return model, route, intervals


def _profile(size, backend, repeats):
    model, route, intervals = _fixture(size)
    topo, _, (parent,), preparation = _capture(model, backend)
    modes = {
        'exhaustive': (False, False),
        'boxes': (True, False),
        'fit': (False, True),
        'both': (True, True),
        'default': (None, None),
    }
    tetrahedra = len(topo.dfnd.network.tetra_atoms)
    original_locate = anchor._locate_anchor
    original_boxes = anchor._TetrahedronBoxes.__init__
    records = {mode: [] for mode in modes}
    digests = set()
    for turn in range(repeats):
        order = modes if turn % 2 == 0 else reversed(modes)
        for mode in order:
            use_boxes, use_bins = modes[mode]
            options = {}
            if use_boxes is not None:
                options['_MIN_BOX_CELLS'] = 0 if use_boxes else tetrahedra + 1
                options['_MIN_BIN_SITES'] = 0 if use_bins else len(model.atoms) + 1
            anchor_times, setup_times = [], []

            def timed_locate(*args, **kwargs):
                start = perf_counter()
                result = original_locate(*args, **kwargs)
                anchor_times.append(perf_counter() - start)
                return result

            def timed_boxes(self, *args):
                start = perf_counter()
                original_boxes(self, *args)
                setup_times.append(perf_counter() - start)

            with (
                patch.multiple(anchor, _locate_anchor=timed_locate, **options),
                patch.object(anchor._TetrahedronBoxes, '__init__', timed_boxes),
            ):
                start = perf_counter()
                result = topo.get_feature_route_access(
                    parent.feature_id, route, intervals=intervals, backend=backend
                )
                elapsed = perf_counter() - start
            if result['status'] != 'measured':
                raise RuntimeError(f'Expected a checked route, got {result["status"]}')
            profile = json.dumps(result, sort_keys=True, default=str).encode()
            digests.add(sha256(profile).hexdigest())
            box_setup = sum(setup_times)
            records[mode].append(
                dict(
                    profile_s=elapsed,
                    anchors_s=sum(anchor_times),
                    boxes_setup_s=box_setup,
                    first_anchor_with_boxes_s=anchor_times[0] + box_setup,
                    anchor_count=len(anchor_times),
                )
            )
    if len(digests) != 1:
        raise RuntimeError(f'Profile depends on the selected filter: {digests}')
    return dict(
        size=size,
        atoms=len(model.atoms),
        tetrahedra=tetrahedra,
        preparation=preparation,
        profile_sha256=digests.pop(),
        medians={
            mode: {k: median(row[k] for row in runs) for k in runs[0]}
            for mode, runs in records.items()
        },
    )


def main():
    """Print setup, anchor and end-to-end profile measurements as JSON."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    parser.add_argument('--repeats', type=int, default=3)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error('--repeats must be positive')
    print(
        json.dumps([_profile(n, args.backend, args.repeats) for n in (3, 5)], indent=2)
    )


if __name__ == '__main__':
    main()
