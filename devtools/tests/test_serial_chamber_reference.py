"""Require all four independent slabs to retain their physical walls."""

from fractions import Fraction as F

from devtools.benchlab import serial_chamber_reference as study


def test_registration_uses_bounds_fixed_before_readback():
    evidence = study.reference()
    assert evidence == study.frozen()
    for name, count in [('original', 20), ('buried', 32)]:
        model = study.model(name)
        assert len(model.atoms) == count
        assert len(evidence[name]) == 4
        for i, room in enumerate(evidence[name]):
            assert len(room['atoms']) == count
            assert [
                j for j, a in enumerate(room['atoms']) if a['kind'] != 'excluded'
            ] == list(range(4 * i, 4 * i + 8))
            for atom, record in zip(model.atoms, room['atoms'], strict=True):
                wall = tuple(map(F, record['wall_nm2']))
                scale = (atom.radius / (atom.radius + model.probe)) ** 2
                assert tuple(map(F, record['contact_nm2'])) == tuple(
                    v * scale for v in wall
                )
                assert 0 <= wall[1] - wall[0] <= F(1, 10**12)
                assert (wall[0] > 0) == (record['kind'] == 'patch')
                before = evidence['original'][i]['atoms']
                if atom.source_id < len(before):
                    lo, hi = map(F, before[atom.source_id]['wall_nm2'])
                    assert max(lo, wall[0]) <= min(hi, wall[1])
