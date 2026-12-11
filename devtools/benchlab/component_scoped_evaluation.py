"""Score the component-scoped prediction on the saved offset-window reference."""

import argparse
import json
from pathlib import Path

from devtools.benchlab.chamber_lineage_evaluation import _read
from devtools.benchlab.component_scoped_lineage import PROTOCOL
from devtools.benchlab.elbow_evaluation import _score_open
from devtools.benchlab.neck_control_reference import landmarks
from devtools.benchlab.neck_control_scores import _component_checks
from devtools.benchlab.offset_window import model
from devtools.benchlab.probe_access_volumes import native_data

PREDICTIONS = '7d2e97225baaef18f0d491f2d142328d3d28f715405f79692e3bc7056483c791'
REFERENCE = '30f3597c0ee1ddc01b9bdf60257a237f206e8270fad7eb6b5c44f328eb9fdccc'


def evaluate() -> dict:
    """Receive the exact reference and score the component without other voids."""
    p = _read('component_lineage_predictions_v1.json.gz', PREDICTIONS)
    refs = _read('offset_window_reference_v1.json.gz', REFERENCE)
    if (
        p['protocol_sha256'] != PROTOCOL
        or p['offset_previous_predictions_sha256'] != refs['predictions_sha256']
    ):
        raise ValueError(
            'The scoped prediction and physical reference must use the same case'
        )
    prediction, ref = p['offset'], refs['states']['offset']
    radius = prediction['cuts'][0]['probe_nm']
    source = model('offset', radius)
    box, _, _ = landmarks('long_arm', source)
    data = native_data(source, backend='python')
    if data.dfn.parameters['result_key'] != prediction['cuts'][0]['result_key']:
        raise ValueError('The open support belongs to a different DFN')
    checks = _component_checks(source, box, prediction, ref, data)
    out = dict(
        schema='topomt.benchlab.component-scoped-lineage.scores/1',
        unit='nm**3',
        predictions_sha256=PREDICTIONS,
        reference_sha256=REFERENCE,
        status=prediction['status'],
        checks=checks,
    )
    if prediction['status'] == 'selected':
        if (
            ref['center_has_four_mouths']
            and ref['one_open_central_region']
            and all(ref['closed_central_boundaries'])
            and all(c['identity_agrees'] for c in checks[1:])
        ):
            out.update(_score_open(source, box, data, prediction, ref['cuts'][0]))
        else:
            out['status'] = 'unqualified_chamber'
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(evaluate(), sort_keys=True, indent=1) + '\n')
