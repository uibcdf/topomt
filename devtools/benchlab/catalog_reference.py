"""Receive a uniform-radius catalog PDB for an independent geometric replay."""

from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import Atom, Box, Model, decode_scalar, point


def uniform_pdb_model(
    pdb: Path, source_sha256: str, radius: Fraction, probe: Fraction
) -> Model:
    """Read authenticated stored coordinates and the received nm steric model."""
    raw = pdb.read_bytes()
    if sha256(raw).hexdigest() != source_sha256:
        raise ValueError('Catalog PDB differs from its independent receipt')
    rows = (s for s in raw.splitlines() if s.startswith((b'ATOM  ', b'HETATM')))
    atoms = tuple(
        Atom(i, point([float(s[k : k + 8]) / 10 for k in (30, 38, 46)]), radius)
        for i, s in enumerate(rows)
    )
    axes = tuple(zip(*(a.center for a in atoms)))
    box = Box(point(tuple(map(min, axes))), point(tuple(map(max, axes))))
    return Model(
        atoms,
        probe,
        box,
        source_sha256,
        interpretation='received_binary64_nm',
    )


def catalog_hull_model(
    pdb: Path, receipt: dict, profile: dict, *, hull_limits: HullLimits | None = None
) -> Model:
    """Verify the original PDB, numerical model and complete atom-center hull."""
    base = uniform_pdb_model(
        pdb,
        receipt['pdb_sha256'],
        decode_scalar(receipt['atom_radius_nm']),
        decode_scalar(profile['probe_nm']),
    )
    if base.digest != profile['input_box_model_sha256']:
        raise ValueError('Atomic model differs from the original catalog receipt')
    model = base.with_center_hull(hull_limits=hull_limits)
    key = (
        'checked_center_hull_model_sha256'
        if 'checked_center_hull_model_sha256' in profile
        else 'center_hull_model_sha256'
    )
    if model.digest != profile[key]:
        raise ValueError('Hull model differs from the original catalog receipt')
    return model
