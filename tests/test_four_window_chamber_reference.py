import json
from fractions import Fraction

import pytest

from devtools.benchlab import four_window_chamber_reference as ref


def test_only_the_two_registered_cap_radii_change():
    crossing = ref.fixture('crossing', 0.09375)
    chamber = ref.fixture('chamber', 0.09375)
    assert len(crossing.atoms) == len(chamber.atoms) == 94
    assert crossing.domain == chamber.domain
    changed = []
    for a, b in zip(crossing.atoms, chamber.atoms, strict=True):
        assert (a.source_id, a.center) == (b.source_id, b.center)
        if a.radius != b.radius:
            changed.append((a.center, a.radius, b.radius))
    assert changed == [
        ((0, 0, z), Fraction(1, 8), Fraction(1, 16))
        for z in [Fraction(-1, 4), Fraction(1, 4)]
    ]
    # Each lateral neighbor shadows its original cap beyond the half-spacing plane.
    cap_neighbors = {a.center: a.radius for a in chamber.atoms}
    h = Fraction(1, 4)
    for z in (-h, h):
        assert all(
            cap_neighbors[x, y, z] == h / 2
            for x, y in [(h, 0), (-h, 0), (0, h), (0, -h)]
        )
    with pytest.raises(ValueError):
        ref.fixture('other', 0.09375)


def test_reference_checks_neck_closure_and_off_center_survival():
    saved = json.loads((ref.CASE / 'reference_v1.json').read_bytes())
    for state, center_contact in [('crossing', '1/8'), ('chamber', '3/16')]:
        assert saved['geometry'][state]['center_contact_nm'] == center_contact
        assert saved['geometry'][state]['neck_closure_nm'] == '1/8'
        rows = saved['profiles'][state]
        assert [r['probe_nm'] for r in rows] == ref.spec()['probe_radii_nm']
        first = rows[0]
        for part in ('hull', 'central'):
            assert (first[part]['regions'], first[part]['openings']) == (1, 4)
            assert all(r[part]['openings'] == 0 for r in rows[1:])
        assert (
            first['central']['volume_nm3']
            == first['central']['components'][0]['volume_nm3']
        )
        assert rows[1]['central']['locations']['center']['free'] == (state == 'chamber')
        assert rows[1]['central']['regions'] > 0
        assert rows[-1]['central']['volume_nm3'] == ['0', '0']


def test_live_chamber_checks_a_sealed_connected_volume():
    saved = json.loads((ref.CASE / 'reference_v1.json').read_bytes())
    row = next(r for r in saved['profiles']['chamber'] if r['probe_nm'] == 0.15625)
    assert ref.reference('chamber', 0.15625) == row
    assert (
        row['central']['locations']['center']['free'] and row['central']['regions'] >= 1
    )


def test_last_connected_volume_is_bracketed_with_all_atoms():
    saved = json.loads((ref.CASE / 'extinction_v1.json').read_bytes())
    assert saved['reference_sha256'] == ref.REFERENCE_SHA
    for state, row in saved['profiles'].items():
        probes = row['cuts']
        lo = max(Fraction(v['probe_nm']) for v in probes if v['regions'])
        hi = min(Fraction(v['probe_nm']) for v in probes if not v['regions'])
        assert list(map(str, (lo, hi))) == row['critical_radius_nm']
        assert 0 < hi - lo <= Fraction(1, 100_000)
        assert all(len(c['topology_sha256']) == 64 for c in probes)
        assert (lo > Fraction(3, 16)) == (state == 'chamber')
