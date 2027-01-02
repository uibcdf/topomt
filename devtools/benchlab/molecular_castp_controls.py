"""Hold an archived frame fixed while controlling radii and CASTp policies."""

from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np

from devtools.benchlab.provider_molecular_panel import DATA
from devtools.benchlab.static_molecular_panel import PROTEIN_SELECTION, arrays_digest
from topomt import pyunitwizard as puw
from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery
from topomt.dfnd.api import _topography_from_dfnd_result


def coordinates_digest(net) -> str:
    """Identify the ordered source sites independently of their radii."""
    return sha256(
        np.ascontiguousarray(net.atom_indices_map, dtype='<i8').tobytes()
        + np.ascontiguousarray(net.atom_coords, dtype='<f8').tobytes()
    ).hexdigest()


def protein_capture(path, topo, profile, cut):
    """Take only radii from the preparation, after verifying every position."""
    from opencastp.molecular import (
        prepare_molecular_system,  # type: ignore[import-untyped]
    )

    net = topo.dfnd.network
    if arrays_digest(net) != cut['input_arrays_sha256']:
        raise ValueError('Protein input differs from the held-out ligand control')
    if profile == 'vdw':
        return topo
    server = profile == 'castp3_protor'
    sites = prepare_molecular_system(
        path,
        selection=PROTEIN_SELECTION,
        radius_profile=profile,
        record_policy='atom' if server else 'preserve',
        terminal_atom_policy='castp3' if server else 'preserve',
    )
    if not np.array_equal(
        sites.atom_indices, net.atom_indices_map
    ) or not np.array_equal(
        puw.get_value(sites.coordinates, to_unit='angstrom'), net.atom_coords * 10
    ):
        raise ValueError('The radius profile changed the PDB axis or coordinates')
    radii = np.asarray(puw.get_value(sites.radii, to_unit='angstrom')) / 10
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity(net.atom_coords, 'nm'),
        puw.quantity(radii, 'nm'),
        atom_indices=net.atom_indices_map,
    )
    if coordinates_digest(net) != coordinates_digest(network):
        raise ValueError('Changed receptor coordinates')
    query = DFNDQuery(
        probe_radius=topo.dfnd.dfn.query.probe_radius,
        connectivity_policy='shared_faces',
        dry_adjacency='face',
    )
    raw = network.get_topography(query=query, backend='rust', workers=1, min_size=0)
    return _topography_from_dfnd_result(None, network, raw)


def _tables(archive, stem, source):
    """Match regions by PDB serial membership, keeping every printed value."""
    rows: dict = defaultdict(dict)
    with ZipFile(archive) as z:
        if z.read(f'{stem}.pdb') != source:
            raise ValueError('Archive PDB mismatch')
        for field in ('poc', 'mouth'):
            for line in z.read(f'{stem}.{field}').splitlines():
                key = int(line.split()[-2])
                rows[key].setdefault(field, []).append(int(line[6:11]))
        for field in ('pocInfo', 'mouthInfo'):
            for line in z.read(f'{stem}.{field}').splitlines()[1:]:
                fields = line.decode('ascii').split()
                key = int(fields[2])
                if field in rows[key]:
                    raise ValueError('Repeated regional row')
                rows[key][field] = fields[3:]
    table = {
        tuple(sorted(r['poc'])): (
            sorted(r.get('mouth', [])),
            r['pocInfo'],
            r['mouthInfo'],
        )
        for r in rows.values()
    }
    if not rows or len(table) != len(rows):
        raise ValueError('Ambiguous archived atom membership')
    return table


def archive_matches(result, source, source_rows, *, case: str = '2pk4') -> dict:
    """Compare the two frozen archives offline against the compatible export."""
    from opencastp import export_castp_archive  # type: ignore[import-untyped]

    with TemporaryDirectory(prefix='topomt-castp-') as folder:
        target = Path(folder) / 'local.zip'
        pdb = Path(folder) / f'{case}.pdb'
        pdb.write_bytes(source)
        serials = {int(i): int(source_rows[i][6:11]) for i in result.atom_indices}
        export_castp_archive(result, target, pdb_file=pdb, atom_serials=serials)
        local = _tables(target, 'opencastp', source)
    matches = {}
    for name in ('CASTp_3.0_server', 'CASTpFold_server'):
        archive = DATA / name / f'{case}.zip'
        if local != _tables(archive, case, source):
            raise ArithmeticError(f'Region or mouth records differ from {name}')
        matches[name] = dict(
            matched_rows=len(local),
            archive_sha256=sha256(archive.read_bytes()).hexdigest(),
        )
    return matches
