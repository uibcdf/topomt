"""Test the preregistered corridor refinement and the fixed-end control."""

from fractions import Fraction as F

from devtools.benchlab import centering_study as study
from devtools.benchlab import transverse_center as center
from devtools.reference_validator.model import point
from devtools.reference_validator.verify.geometry import _squared
from topomt import pyunitwizard as puw


def test_square_stations_include_an_exact_maximum_under_a_change_of_mesh():
    parent = study.sources()
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        result = study.straight(parent)
    for meshes in result.values():
        assert meshes['16']['stations'] == meshes['20']['stations']
        for row in meshes.values():
            assert len(row['stations']) == 7
            for section in row['stations']:
                assert section['resolved']
                assert section['candidate_nm'] == section['seed_nm']
            shifted = row['offset']
            assert shifted['resolved']
            assert (
                _squared(center.coordinates(shifted), point((F(-1, 4), 0, 0)))
                <= center.GAP**2
            )


def test_reject_larger_radius_when_a_wall_or_unresolved_section_remains():
    best = dict(capacity_nm=['1', '2'])
    sample = dict(clear=True, capacity_nm=['3', '4'])
    trial = dict(metrics=sample, strip_clear=True, stations=[dict(resolved=True)])
    assert study.improves(trial, best)
    assert not study.improves(dict(trial, strip_clear=False), best)
    assert not study.improves(dict(trial, stations=[dict(resolved=False)]), best)
    assert not study.improves(dict(trial, metrics=dict(sample, clear=False)), best)
    assert not study.improves(trial, dict(capacity_nm=['2', '3']))


def test_the_bend_recovers_a_wider_passage_without_changing_ends():
    parent = study.sources()
    model = study.bend_model()
    start = parent['bent']['1.4']['matched_ends']['metrics']
    trial = study.refine(model, start, segments=8, span=1)
    assert study.improves(trial, start)
    assert len(trial['stations']) == 7
    assert trial['metrics']['points_nm'][::8] == start['points_nm'][::8]
    assert all(
        F(s['bounds_nm'][1]) - F(s['bounds_nm'][0]) <= center.GAP
        for s in trial['stations']
    )


DIGEST = 'b636bcf199bd1b7fb72d71c07b4e589efc09e482edb016b2bb292c381f0bc2ae'


def _archive():
    return study._read(study.tube.CASE / 'centering_v1.json.gz', DIGEST)


def test_archive_preserves_failures_tolerances_and_both_endpoint_policies():
    saved = _archive()
    assert saved['protocol_sha256'] == study.PROTOCOL
    assert saved['parent_sha256'] == study.PARENT and saved['length_unit'] == 'nm'
    assert saved['straight'] == study.straight(study.sources())
    bend = saved['bend']
    assert set(bend['trials']) == {'8x1', '8x2', '16x1', '16x2'}
    assert bend['selected'] == '16x1'
    trial = bend['trials']['16x1']
    assert bend['passage']['openings'] == [2, 3]
    assert len(bend['passage']['segments']) == 16
    for row in bend['trials'].values():
        assert study.improves(row, bend['start'])
        assert not study.improves(row, trial['metrics'])
        assert len(row['spacing_nm']) == row['segments'] == len(row['stations']) + 1
    fixed = bend['original_ends']
    source = study.sources()['bent']['1.4']['distance_routes'][0]['trials']['8']
    assert fixed['strip_clear'] and not study.improves(fixed, source)
    assert fixed['metrics']['capacity_nm'] == source['capacity_nm']
    assert fixed['metrics']['atoms'] == [141, 142]
    model = study.bend_model()
    ends = study._path(bend['supplied'])
    proof = study.check(model, study._path(trial['metrics']), (ends[0], ends[-1]), 2)
    assert proof == bend['endpoint_proof'] and proof['atom_checks'] == 2304
    assert proof['bound_nm'] == trial['metrics']['capacity_nm']
    assert F(bend['supplied']['capacity_nm'][1]) < F(proof['bound_nm'][0])


def test_standalone_reader_recomputes_clearance_with_only_the_downloads(
    tmp_path, monkeypatch
):
    import json
    import shutil
    from typing import Any

    case = study.tube.CASE
    for source in (case / 'centering_v1.json.gz', study.catalog.PDBS[study.CASE]):
        shutil.copyfile(source, tmp_path / source.name)
    nb = json.loads((case / 'inspect_centering.ipynb').read_text())
    monkeypatch.chdir(tmp_path)
    namespace: dict[str, Any] = {}
    cells = [c for c in nb['cells'] if c['cell_type'] == 'code']
    for i, cell in enumerate(cells, 1):
        assert cell['execution_count'] == i and cell['outputs']
        if 'plot' not in cell['metadata'].get('tags', []):
            exec(''.join(cell['source']), namespace)
    assert namespace['bend'] == _archive()['bend']
    assert namespace['checked_pairs'] == 2304
