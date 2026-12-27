"""Keep two atom sites of the same residue distinct on a synthetic channel."""

import pickle
from fractions import Fraction as F
from itertools import product

import molsysmt as msm
import pytest

import topomt as tpm
from devtools.benchlab.mapped_wall_polarity import capture_polarity
from devtools.benchlab.route_chemistry import hydrophobic_route, route_composition
from topomt import pyunitwizard as puw

CA = (5, 22, 39, 56)
CB = (8, 25, 42, 59)
LEFT = (8, 25, 42, 56)
RIGHT = (5, 22, 39, 59)
SELECTED = tuple(sorted(CA + CB))


def _peptides():
    chem = pytest.importorskip('rdkit.Chem')
    if not hasattr(msm.physchem, 'get_hydrophobic_sites'):
        pytest.skip('MolSysMT hydrophobic sites are unavailable')
    peptide = chem.MolFromSequence('GLG')
    assert peptide.GetNumAtoms() == 17
    pair = chem.CombineMols(peptide, peptide)
    molecule = chem.CombineMols(pair, pair)
    conformer = chem.Conformer(68)
    # The geometry is authored only for the eight selected sites. All four
    # complete tripeptide graphs remain available for chemical recognition.
    for g, (y, z) in enumerate(product((-2.5, 2.5), repeat=2)):
        for i, x in ((LEFT[g], -0.78125), (RIGHT[g], 0.78125)):
            conformer.SetAtomPosition(i, (x, y, z))
    molecule.AddConformer(conformer)
    source = msm.convert(molecule, to_form='molsysmt.MolSys')
    names = msm.get(source, element='atom', atom_name=True)
    assert tuple(i for i, name in enumerate(names) if name == 'CB') == CB
    assert all(names[i] == 'CA' for i in CA)
    # RDKit's monomer information supplies residue identity. The MolSysMT
    # graph importer supplies molecules and atom names, without the groups.
    owners = msm.get(source, element='atom', molecule_index=True)
    groups: dict[tuple[int, int, str], int] = {}
    axis = []
    for i, atom in enumerate(molecule.GetAtoms()):
        info = atom.GetPDBResidueInfo()
        key = (owners[i], info.GetResidueNumber(), info.GetResidueName())
        axis.append(groups.setdefault(key, len(groups)))
    assert len(groups) == 12
    source.topology.set_atom_molecules(None)
    source.topology.reset_groups(n_groups=len(groups))
    source.topology.groups['molecule_index'] = [k[0] for k in groups]
    source.topology.groups['group_id'] = [str(k[1]) for k in groups]
    source.topology.groups['group_name'] = [k[2] for k in groups]
    source.topology.atoms['group_index'] = axis
    assert msm.get(source, element='atom', molecule_index=True) == list(owners)
    return source


@pytest.fixture(scope='module')
def residue_channel():
    source = _peptides()
    topo = tpm.get_topography(
        source,
        method='dfnd',
        selection=list(reversed(SELECTED)),
        connectivity_policy='shared_faces',
        hydrogen_policy='include',
        wall_chemistry='hydrophobic_sites',
        min_size=0,
        backend='python',
        workers=1,
        probe_radius=puw.quantity(1.4, 'angstroms'),
    )
    (parent,) = topo.get_features(by='type', value='channel')
    return source, topo, parent.feature_id


def _path():
    return puw.quantity([[-0.78125, 0, 0], [0.78125, 0, 0]], 'angstroms')


def test_reference_sites_and_group_score_answer_different_questions(residue_channel):
    source, topo, fid = residue_channel
    row = hydrophobic_route(
        topo, fid, _path(), objective='axial', current_system=source
    )
    wall = row['wall']
    assert wall['sites']['atom_source_indices'].tolist() == list(range(68))
    assert wall['labels']['match']['atom_indices'] == CB
    assert wall['labels']['unmatched']['atom_indices'] == CA
    for weight in ('wall', 'contact', 'count'):
        assert wall['labels']['match']['fraction_of_known'][weight][
            'value'
        ] == pytest.approx(0.5)
    left, right = row['route']['profile']['spans']
    assert left['atom_indices'] == LEFT and right['atom_indices'] == RIGHT
    assert left['by_label']['match'] == CB[:3]
    assert right['by_label']['match'] == CB[3:]
    score = capture_polarity(topo, fid, source, scale='grantham').read(
        current_system=source
    )
    assert score['chemical_graph_key'] == wall['chemical_graph_key']
    assert [
        (g['index'], g['id'], g['name'], g['wall_atom_indices'])
        for g in score['groups']
    ] == [
        (1 + 3 * i, '2', 'LEU', (a, b))
        for i, (a, b) in enumerate(zip(CA, CB, strict=True))
    ]
    for lo, hi in score['mean'].values():
        assert lo <= F('4.9') <= hi and hi - lo < F(1, 10**12)


def test_partial_annotations_and_saved_read_keep_their_units(
    residue_channel, monkeypatch
):
    source, topo, fid = residue_channel
    annotated = msm.copy(source)
    names = msm.get(annotated, element='group', group_name=True)
    annotated.topology.groups['group_name'] = [
        None if i == 4 else v for i, v in enumerate(names)
    ]
    score = capture_polarity(topo, fid, annotated, scale='grantham')
    labels: dict[int, str | None] = {
        i: 'alpha' if i in CA else 'beta' for i in SELECTED if i != 8
    }
    labels[22] = None
    wall = topo.get_feature_wall_profile(fid)
    manual = wall.composition(labels, label_source='withheld CA and CB')
    assert manual['unknown']['atom_indices'] == (8, 22)
    route = route_composition(
        topo,
        fid,
        _path(),
        objective='axial',
        source_id=wall.source_id,
        atom_labels=labels,
        label_source='withheld CA and CB',
    )
    snapshot = pickle.dumps((score, manual, route))

    def fail(*args, **kwargs):
        pytest.fail('Replayed assignment')

    monkeypatch.setattr(msm.physchem, 'get_polarity', fail)
    monkeypatch.setattr(msm.physchem, 'get_hydrophobic_sites', fail)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        saved, historical, old = pickle.loads(snapshot)
        checked = saved.read(current_system=annotated)
        assert checked['composition']['unknown']['atom_indices'] == (22, 25)
        with pytest.raises(ValueError, match='group'):
            saved.read(current_system=source)
        assert checked['group_scores'] == {k: F('4.9') for k in ('1', '7', '10')}
        for w in ('wall', 'contact', 'count'):
            for result in (historical, checked['composition']):
                assert result['coverage'][w]['value'] == pytest.approx(0.75)
            assert historical['labels']['alpha']['possible_fraction'][
                w
            ] == pytest.approx((3 / 8, 5 / 8))
        old_area = puw.get_value(historical['total']['wall']['area'], to_unit='pm**2')
        assert old_area == pytest.approx(
            puw.get_value(manual['total']['wall']['area'], to_unit='nm**2') * 10**6
        )
        assert tpm.get_attribution(checked) and tpm.get_attribution(old)
        assert old['profile']['coverage'] == (F(3, 4),) * 2
        assert old['profile']['unknown_nm'] == (F(5, 128),) * 2
        assert [s['missing'] for s in old['profile']['spans']] == [(8,), (22,)]


def test_relabel_the_saved_public_profile_without_repeating_site_recognition(
    residue_channel, monkeypatch
):
    source, topo, fid = residue_channel

    def fail(*args, **kwargs):
        pytest.fail('Repeated recognition')

    monkeypatch.setattr(msm.physchem, 'get_hydrophobic_sites', fail)
    axis = topo.get_feature_route_profile(fid, _path(), objective='axis')
    saved = pickle.dumps(axis)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        restored = pickle.loads(saved)
        result = restored.hydrophobic_composition()
        assert result['source_check'] == 'historical'
        assert result['sites']['attribution']['items']
        assert result['method'] == 'molsysmt_hydrophobic_sites'
        assert result['labels']['match']['fraction_of_known']['value'] == 0.5
        assert result['labels']['unmatched']['fraction_of_known']['value'] == 0.5
        assert result['spans'][0]['by_label']['match'] == CB[:3]
        assert result['spans'][1]['by_label']['match'] == CB[3:]
        result['sites']['hydrophobic_atom_indices'][:] = -1
        verified = restored.hydrophobic_composition(current_system=msm.copy(source))
        assert verified['source_check'] == 'verified'
        assert tuple(verified['sites']['hydrophobic_atom_indices']) == CB
        assert verified['selected_atom_indices'] == SELECTED
        assert (
            verified['chemical_graph_key']
            == topo.get_feature_wall_profile(fid).hydrophobic_composition()[
                'chemical_graph_key'
            ]
        )
        assert tpm.get_attribution(verified)
        labels = {
            i: 'alpha' if i in CA else 'beta' for i in SELECTED if i not in (8, 22)
        }
        reduced = restored.composition(labels, label_source='withheld pair')
        assert reduced['coverage']['value'] == 0.75
        assert reduced['labels']['alpha']['possible_fraction'] == (0.375, 0.625)
        assert [s['missing'] for s in reduced['spans']] == [(8,), (22,)]
        assert tuple(
            puw.get_value(x, to_unit='pm') for x in reduced['unknown_length_interval']
        ) == pytest.approx((39.0625,) * 2)
    moved = msm.copy(source)
    xyz = puw.get_value(msm.get(moved, coordinates=True), to_unit='nm').copy()
    xyz[0, 8, 0] += 0.05
    moved.structures.coordinates = puw.quantity(xyz, 'nm')
    with pytest.raises(ValueError, match='geometry'):
        restored.hydrophobic_composition(current_system=moved)
