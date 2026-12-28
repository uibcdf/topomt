"""Replay the ordered four-room channel through both strict backends."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import axial_chain_reference as study
from devtools.benchlab import rectangular_registration as checks
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _capture, _state
from devtools.benchlab.probe_access_volumes import _check_model
from topomt.dfnd.core._native_clipping import _load_installed_extension
from topomt.topography.Topography import Topography

RECEIPT = '93b6b527ae36c0c0ef120a46c4913a14d22565a1a516a0e7dc460aaa98c42c84'


def captured_channel() -> Topography:
    """Return the strict five-ring capture used by the BenchLab reader."""
    topo, _, _, _ = _capture(study.model(), 'python')
    return topo


def sweep(source, backend):
    """Check physical ownership at each probe and retain both graph digests."""
    records = []
    for row in study.frozen()['sweep']:
        model = replace(source, probe=F(row['probe_nm']))
        topo, raw, parents, _ = _capture(model, backend)
        _check_model(topo.dfnd, model)
        types, _ = checks._ownership(
            topo, parents, study.anchors(), row['rooms'], backend
        )
        records.append(
            dict(probe_nm=row['probe_nm'], types=types, state=_state(topo, raw))
        )
    return records


def measurements(report):
    """Compare the ordered public intervals with the all-atom reference."""
    ref = study.frozen()
    chain = report['chamber_chain']
    if report['status'] != 'resolved' or chain['status'] != 'resolved':
        raise ArithmeticError('The full axial chain was not resolved')
    rooms = chain['rooms']
    return dict(
        partition_key=chain['partition_key'],
        first_joins=[c['first_join_throat_indices'] for c in report['cores']],
        limiting_atoms=[t['atom_indices'] for t in report['throats']],
        incidences=[
            dict(
                exterior=len(room['opening_ids']),
                sides=sorted([i, side] for i, side in room['portal_sides'].items()),
            )
            for room in rooms
        ],
        volume_nm3=[
            checks.checked_bounds(
                checks._values(room['volume_interval'], 'nm**3'), part['volume_nm3'], 9
            )
            for room, part in zip(rooms, ref['parts'], strict=True)
        ],
        area_nm2=[
            checks.checked_bounds(
                checks._values(row['area_interval'], 'nm**2'), portal['area_nm2'], 9
            )
            for row, portal in zip(chain['portals'], ref['portals'], strict=True)
        ],
    )


def _receive(model, backend):
    rows = sweep(model, backend)
    topo, raw, (parent,), _ = _capture(model, backend)
    fid = parent.feature_id
    before = topo.to_records()
    report = topo.get_feature_axial_capacity(
        fid, backend=backend, include_chamber_chain=True
    )
    for room, x in zip(
        report['chamber_chain']['rooms'], (-112, None, None, 112), strict=True
    ):
        atoms = {
            a.source_id
            for a in model.atoms
            if x is not None and a.center[0] == x * study.UNIT
        }
        if {i for m in room['mouth_ids'] for i in topo[m].atom_indices} != atoms:
            raise ArithmeticError('The atoms of a terminal mouth changed')
    if _state(topo, raw) != rows[0]['state'] or topo.to_records() != before:
        raise ArithmeticError('The chain changed its parent')
    return dict(sweep=rows, channel_id=fid, chain=measurements(report))


def frozen() -> dict:
    """Read the pinned observations for these reference intervals."""
    row = _read(study.CASE / 'axial_chain_dfnd_v1.json.gz', RECEIPT)
    if row['reference_sha256'] != study.REFERENCE or row['backends'] != [
        'python',
        'rust',
    ]:
        raise ValueError('The reference or backend panel changed')
    return row['cases']


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    extension = _load_installed_extension()
    if args.output.exists() or extension is None or not extension.__file__:
        parser.error('Use a new output path and make the Rust companion available')

    original = study.model()
    cases = {}
    for case, source in (
        ('original', original),
        ('reversed', replace(original, atoms=tuple(reversed(original.atoms)))),
    ):
        cases[case] = _receive(source, 'python')
        if cases[case] != _receive(source, 'rust'):
            raise ArithmeticError(f'The strict backends disagree for {case}')
    _write(
        args.output,
        dict(
            reference_sha256=study.REFERENCE,
            rust_sha256=sha256(Path(extension.__file__).read_bytes()).hexdigest(),
            backends=['python', 'rust'],
            cases=cases,
        ),
    )
