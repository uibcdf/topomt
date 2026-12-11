"""A mesh perturbation cannot alter the prescribed atomic exclusion set."""

import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256

import pytest

from devtools.benchlab import buried_split_reference as study


def test_nested_balls_and_empty_circumsphere():
    model = study.fixture('narrow_interval')
    assert len(model.atoms) == 20
    cell = study.central_cell(model)
    assert study.volume(cell) > 0
    bad = replace(model.atoms[-1], radius=Fraction(3, 16))
    with pytest.raises(ValueError, match='contained'):
        study.central_cell(replace(model, atoms=(*model.atoms[:-1], bad)))


@pytest.fixture(scope='module')
def replay():
    return study.run()


def test_certified_split_and_terminal_owners(replay):
    for name, between in [
        ('throat_first', (2, 2)),
        ('narrow_interval', (2, 2)),
        ('reverse', (1, 1)),
        ('simultaneous', None),
    ]:
        result = replay['cases'][name]
        assert ('between' in result) == bool(between)
        for key, pair in [('start', (1, 2)), ('between', between), ('after', (2, 1))]:
            if not pair:
                continue
            row = result[key]
            assert (row['hull']['regions'], row['hull']['openings']) == pair
            assert row['local']['regions'] == pair[0]
            for proof in (row['hull'], row['local']):
                a, b = [proof['locations'][i] for i in ('west', 'east')]
                assert a['free'] and b['free']
                assert (a['region'] == b['region']) == (pair[0] == 1)


def test_frozen_reference(replay):
    raw = (study.CASE / 'buried_split_reference_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == (
        '0db251e3877decc49c08f133f975946d063bc26d6309d7ca64f93c71e85dfbe0'
    )
    assert json.loads(gzip.decompress(raw)) == replay
