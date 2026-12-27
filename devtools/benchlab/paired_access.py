"""Compare one mapped probe center across two uncut views for TopoMT #204."""

from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence
from typing import Any

import molsysmt as msm

import topomt as tpm


def _participants(indices, keys):
    groups = defaultdict(list)
    for index in indices:
        copy, atom = keys[index]
        groups[copy].append(atom)
    return {copy: tuple(sorted(labels)) for copy, labels in groups.items()}


def _view(source, keys, copies, position, probe, frame):
    selected = sorted(i for i, (copy, _) in keys.items() if copy in copies)
    row = dict(
        copies=copies,
        source_atoms={i: keys[i] for i in selected},
        profile=None,
        sample=None,
        openings=None,
        wall=None,
        failure=None,
    )
    try:
        topo = tpm.get_topography(
            source,
            method='dfnd',
            selection=msm.select(source, selection=selected),
            structure_indices=frame,
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
            hydrogen_policy='include',
            probe_radius=probe,
            min_size=0,
            backend='python',
            workers=1,
        )
        profile = topo.get_probe_access_profile(position, backend='python')
    except (ValueError, RuntimeError) as exc:
        row['failure'] = f'{type(exc).__name__}: {exc}'
        return row
    if (
        list(topo.dfnd.mesh.atoms.index_map) != selected
        or profile['structure_index'] != frame
    ):
        raise ValueError('DFND captured a different selection or structure')
    (sample,) = profile['samples']
    atoms = topo.dfnd.mesh.atoms
    row.update(
        profile=profile,
        sample=sample,
        atoms_nm={
            i: (tuple(map(float, xyz)), float(r))
            for i, xyz, r in zip(selected, atoms.coords, atoms.radii, strict=True)
        },
    )
    if sample['openings'] is not None:
        row['openings'] = {
            oid: _participants(opening['atom_indices'], keys)
            for oid, opening in sample['openings'].items()
        }
    if sample['feature_id'] is not None:
        contacts = topo.get_feature_atom_contacts(sample['feature_id'])
        if contacts['component_key'] != sample['component_key']:
            raise ValueError('Wall and anchor have different owners')
        row['wall'] = _participants(contacts['wall_atom_indices'], keys)
    return row


def _access(view):
    sample = view['sample']
    if (
        sample is not None
        and sample['fit'] == 'free'
        and view['profile']['hull'] == 'interior'
    ):
        return sample['access']
    return None


def paired_access(
    source: Any,
    keys: Mapping[int, tuple[str, str]],
    *,
    receptor: str,
    partners: Iterable[str],
    positions: Sequence[Any],
    probe: Any,
    frame: int = 0,
) -> dict[str, Any]:
    """Rebuild the receptor and assembly at one supplied site and radius.

    Parameters
    ----------
    source : molecular system
        One MolSysMT system with the placed assembly.
    keys : mapping
        Original atom index to (assembly copy, stable atom label within copy).
        Include all intended heavy atoms of each participant.
    receptor, partners : str, iterable of str
        One receptor copy and one or more distinct partner copies.
    positions : sequence of length quantities
        Candidate Cartesian centers in this frame. Exactly one permits a query.
    probe : length quantity
        Probe radius for both views.
    frame : int
        Zero-based structure index.

    Returns
    -------
    dict
        Both profiles, source keys, participant supports and a point contrast.
        Missing or multiple positions leave both views unmeasured.

    Raises
    ------
    ValueError
        Invalid copy correspondence or inconsistent captured source.
    """
    copies = (receptor, *partners)
    if (
        len(copies) < 2
        or len(set(copies)) != len(copies)
        or not set(copies) <= {copy for copy, _ in keys.values()}
        or len(set(keys.values())) != len(keys)
        or not keys.keys() <= set(msm.select(source, selection='all'))
    ):
        raise ValueError('A unique atom and copy mapping is required')
    result: dict[str, Any] = dict(
        frame=frame,
        probe=probe,
        copies=copies,
        match='unique',
        receptor=None,
        assembly=None,
        contrast='unresolved',
    )
    if len(positions) != 1:
        result['match'] = 'ambiguous' if len(positions) else 'missing'
        return result
    for label, chosen in (('receptor', (receptor,)), ('assembly', copies)):
        result[label] = _view(source, keys, chosen, positions[0], probe, frame)
    bare, full = result['receptor'], result['assembly']
    if bare['profile'] is not None and full['profile'] is not None:
        if (
            bare['profile']['position_nm'] != full['profile']['position_nm']
            or bare['sample']['probe_radius'] != full['sample']['probe_radius']
            or any(full['atoms_nm'][i] != atom for i, atom in bare['atoms_nm'].items())
        ):
            raise ValueError('Both views must use the same receptor, center and probe')
    states = _access(bare), _access(full)
    result['contrast'] = {
        ('open', 'open'): 'both_open',
        ('open', 'enclosed'): 'lost_access',
        ('enclosed', 'enclosed'): 'both_enclosed',
    }.get(states, 'unresolved')
    return result
