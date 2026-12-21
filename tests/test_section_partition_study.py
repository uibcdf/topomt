"""Keep the independently checked section comparisons executable as receipts."""

from fractions import Fraction as F

from devtools.benchlab import section_partition_study as study


def _record(case, filename, digest):
    path = study.curved.CASE.parent / case / filename
    record = study._read(path, digest)
    assert record['protocol_sha256'] == study.PROTOCOL
    return record['results']


def test_three_y_frontiers_and_multiple_bend_separators_are_retained():
    name = 'section_partition_v1.json.gz'
    bend = _record(
        'curved_tube_120',
        name,
        'c2d5eade0394b3b5664ac95b03d64b552bc37afd3ff3438ad365e2534c574ce0',
    )
    assert set(bend) == {'area_1/16', 'area_1/8', 'clearance'}
    assert all(r['status'] == 'separating' for r in bend.values())
    assert bend['area_1/16']['position_nm'] != bend['clearance']['position_nm']
    y = _record(
        'branched_tube_y',
        name,
        'b558106f4de3b3e2fa38d0cdf30e9d5d5f5fd3c84581f8f818f10fc3a749d512',
    )
    assert set(y) == {'1', '2', '3'}
    assert all(
        r['isolates_requested_arm'] for group in y.values() for r in group.values()
    )


def test_rejoining_transfers_and_chamber_windows_retain_physical_owners():
    name = 'section_partition_v1.json.gz'
    sides = _record(
        'channel_with_rejoining_side_arm',
        name,
        'c659250f0247f95c26732ade0d33d0b90341e12efa29bef5f59c62034a703b62',
    )
    assert sides['rejoined_enlarged_wall']['status'] == 'bypass'
    assert sides['rejoined_left_blocked']['status'] == 'separating'
    chamber = _record(
        'chamber_with_four_windows',
        name,
        'b540864a56a9760576f7963d4d1789bcd29a76e5a19f39202cb2b4af40d0e626',
    )
    assert len(chamber['0.09375']['original_center_openings']) == 4
    assert not chamber['0.1328125']['original_center_openings']
    assert F(chamber['0.1328125']['central_volume_nm3'][0]) > 0


def test_connector_planes_and_near_closure_records_distinguish_volume_from_fit():
    lattice = _record(
        'paired_channel_junctions',
        'section_partition_v1.json.gz',
        '42ac8b6af2dda9bfb0d1a3642a10c932e4f05c574ffc2bc20b088b24d2366a12',
    )
    connector = lattice['paired_channel_junctions']['connector']
    assert len(connector['boundaries']) == 2
    assert all(r['status'] == 'separating' for r in connector['boundaries'])
    parents = [
        set(r['opening_ids'])
        for r in lattice['four_arm_crossing']['remaining_components']
    ]
    assert len(set.intersection(*parents)) == 2
    tube = _record(
        'two_chamber_tube',
        'section_partition_threshold_v1.json.gz',
        'c86188a7189eaf774dc6f83c44578b993f3dfa221520b130e9737cbd9a899917',
    )
    left, right = tube['lower']['parts'].values()
    assert left['regions'].keys() & right['regions'].keys()
    assert tube['upper']['status'] == 'unavailable'
