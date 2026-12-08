"""Receive a uniform-radius catalog PDB for an independent geometric replay."""

from hashlib import sha256
from pathlib import Path

from devtools.reference_validator.model import Atom, Box, Model, decode_scalar, point


def catalog_hull_model(pdb: Path, receipt: dict, profile: dict) -> Model:
    """Verify the original PDB, numerical model and complete atom-center hull."""
    raw = pdb.read_bytes()
    if sha256(raw).hexdigest() != receipt['pdb_sha256']:
        raise ValueError('Catalog PDB differs from its independent receipt')
    radius = decode_scalar(receipt['atom_radius_nm'])
    rows = (s for s in raw.splitlines() if s.startswith((b'ATOM  ', b'HETATM')))
    atoms = tuple(
        Atom(i, point([float(s[k : k + 8]) / 10 for k in (30, 38, 46)]), radius)
        for i, s in enumerate(rows)
    )
    axes = tuple(zip(*(a.center for a in atoms)))
    box = Box(point(tuple(map(min, axes))), point(tuple(map(max, axes))))
    base = Model(
        atoms,
        decode_scalar(profile['probe_nm']),
        box,
        receipt['pdb_sha256'],
        interpretation='received_binary64_nm',
    )
    if base.digest != profile['input_box_model_sha256']:
        raise ValueError('Atomic model differs from the original catalog receipt')
    model = base.with_center_hull()
    key = (
        'checked_center_hull_model_sha256'
        if 'checked_center_hull_model_sha256' in profile
        else 'center_hull_model_sha256'
    )
    if model.digest != profile[key]:
        raise ValueError('Hull model differs from the original catalog receipt')
    return model
