"""Replay the four public PDBs from a wheel under both dry adjacency policies."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

import topomt as tpm
from devtools.benchlab import nested_well
from devtools.benchlab.depression_replay import _query, _topology, read
from devtools.benchlab.depression_sections import CASES, source_models
from devtools.benchlab.static_morphology_closeout import _atom_roles
from devtools.benchlab.synthetic_inventory import CATALOG, STUDIES
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.model import Tetrahedron, point
from devtools.reference_validator.verify.geometry import contains
from devtools.reference_validator.verify.polytope import _cross, _dot
from topomt.dfnd.identity import _digest


def geometry_key(graph: dict) -> str:
    """Normalize only the two query-scoped identities across dry policies."""
    payload = {k: graph[k] for k in ('nodes', 'patches', 'seams')}
    for table, key in (
        ('components', 'component_key'),
        ('openings', 'external_link_key'),
    ):
        payload[table] = [
            {k: v for k, v in item.items() if k != key} for item in graph[table]
        ]
    return _digest('geometry', payload)


def verify_files(
    target: Path, module: Path, extension: Path, pdb: Path, digest: str
) -> None:
    """Reject a checkout import, editable native library or changed public input."""
    for path, package in ((module, 'topomt'), (extension, 'topomt_dfnd_rust')):
        if not path.resolve(strict=True).is_relative_to(
            target.resolve(strict=True) / package
        ):
            raise ValueError('The loaded package must be under the installation target')
    if not pdb.resolve(strict=True).is_relative_to(target.resolve(strict=True)):
        raise ValueError('PDB outside the installation target')
    if sha256(pdb.read_bytes()).hexdigest() != digest:
        raise ValueError('BenchLab PDB digest changed')


def check_overlap(left: tuple, right: tuple, polygon: list, area2: F) -> None:
    """Require a positive polygon on two opposite supporting faces."""
    # Independently sum oriented projections around the closed polygon.
    normals = [
        _cross(a, b) for a, b in zip(polygon, polygon[1:] + polygon[:1], strict=True)
    ]
    n = tuple(map(sum, zip(*normals, strict=True)))
    if area2 <= 0 or _dot(n, n) != 4 * area2:
        raise ArithmeticError('Dry contact has an invalid area')
    plane = _dot(n, polygon[0])
    if any(_dot(n, p) != plane for p in polygon):
        raise ArithmeticError('Expected a planar contact')
    sides = []
    for vertices in (left, right):
        heights = [_dot(n, p) - plane for p in vertices]
        tetra = Tetrahedron(vertices)
        if heights.count(0) != 3 or not all(contains(tetra, p) for p in polygon):
            raise ArithmeticError('Polygon outside the common face')
        sides.append(sum(heights))
    if sides[0] * sides[1] >= 0:
        raise ArithmeticError('Expected opposite cells on the common face')


def _partial_pairs(topo, model):
    xyz = {a.source_id: a.center for a in model.atoms}
    cells = topo.dfnd.dfn.region_graph['cells']
    count = 0
    for row in topo.dfnd.dfn.components.dry:
        for edge in row.raw_record['dry_edges']:
            area2 = F(edge['area_squared_nm4'])
            if area2 <= 0:
                raise ArithmeticError('Dry contact without area')
            i, j = (edge[k + '_tetrahedron_id'] for k in ('source', 'target'))
            a, b = (set(cells[k]['atom_indices']) for k in (i, j))
            if len(a & b) == 3:
                continue
            check_overlap(
                tuple(xyz[u] for u in sorted(a)),
                tuple(xyz[u] for u in sorted(b)),
                [point(list(map(F, v))) for v in edge['polygon_nm']],
                area2,
            )
            count += 1
    return count


def replay(case: str, target: Path) -> dict:
    """Check the installed graphs against the archived face query and reload."""
    from topomt_dfnd_rust import _dfn_clip

    ref = read(case)
    native = Path(_dfn_clip.__file__)
    catalog = target.resolve() / 'topomt/data/synthetic'
    verify_files(
        target, Path(tpm.__file__), native, catalog / f'{case}.pdb', ref['pdb_sha256']
    )

    def sources(path):
        return {p.name: sha256(p.read_bytes()).hexdigest() for p in path.glob('*.pdb')}

    packaged = sources(catalog)
    if packaged != sources(CATALOG):
        raise ValueError('Packaged catalogue differs from the source')
    model = source_models(case)[1]
    expected = ref['result']
    out = dict(
        case=case,
        pdb_sha256=ref['pdb_sha256'],
        clipper_sha256=sha256(native.read_bytes()).hexdigest(),
        packaged_pdb_count=len(packaged),
        version=tpm.__version__,
    )
    geometry = None
    for policy in ('face', 'positive_area'):
        topo = _query(case, 'rust', policy, catalog=catalog)
        if topo.dfnd.dfn.query.dry_adjacency != policy:
            raise ArithmeticError('Changed adjacency')
        observed = _topology(topo, model, ref['received'], policy)
        current = geometry_key(topo.dfnd.dfn.region_graph)
        if geometry is not None and current != geometry:
            raise ArithmeticError('Wet geometry changed with dry adjacency')
        geometry = current
        dry = observed.pop('dry')
        for key, value in observed.items():
            if policy == 'positive_area' and key == 'wet_key':
                continue
            if expected[key] != value:
                raise ArithmeticError(f'{case} changed {key} under {policy}')
        if policy == 'face':
            if dry != expected['dry']:
                raise ArithmeticError('Installed face graph differs from the archive')
        elif (
            dry['support_key'] != expected['dry']['support_key']
            or _partial_pairs(topo, model) != dry['additional_pairs']
        ):
            raise ArithmeticError('Changed dry ownership or partial contacts')
        saved = _restore(topo)
        if saved.to_records() != topo.to_records() or _topology(
            saved, model, ref['received'], policy
        ) != dict(**observed, dry=dry):
            raise ArithmeticError('Graph or public readback changed')
        if (
            case == 'surface_funnel'
            and _atom_roles(saved, expected['path']['feature_id']) != expected['roles']
        ):
            raise ArithmeticError('Restored contact attribution changed')
        out[policy] = dict(dry=dry, wet_key=observed['wet_key'])
        out['geometry_key'] = geometry
    if case == nested_well.CASE:
        if nested_well.study(catalog) != json.loads(
            (STUDIES / case / 'smaller_probe_v1.json').read_text()
        ):
            raise ArithmeticError('Smaller probe cut changed')
        out['nested_cuts_verified'] = True
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('target', type=Path)
    args = parser.parse_args()
    print(json.dumps(replay(args.case, args.target), indent=2, sort_keys=True))
