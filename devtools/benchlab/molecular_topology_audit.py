"""Compare hull openings and local OpenCASTp boundaries on matched structures."""

import argparse
import json
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from devtools.benchlab.carrier_boundary import ReferenceMap, cover_triangle, restrict
from devtools.benchlab.catalog_topology import _received_model
from devtools.benchlab.layer_reference import _fixed
from devtools.benchlab.molecular_aperture import face_interval, face_inventory
from devtools.benchlab.molecular_castp_controls import (
    archive_matches,
    coordinates_digest,
    protein_capture,
)
from devtools.benchlab.molecular_pocket_trace import protein_trace
from devtools.benchlab.molecular_probe_sites import atom_axis
from devtools.benchlab.provider_molecular_panel import DATA, _archive_pdb
from devtools.benchlab.shell_proposal import propose_weighted
from devtools.benchlab.static_molecular_panel import (
    MOLECULAR,
    PROTEIN_SELECTION,
    _capture,
    _opencastp_identity,
    _parents,
    _xyz,
    arrays_digest,
)
from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import Model, decode_point, record_digest
from devtools.reference_validator.power_contracts import PowerLimits, domain_planes
from devtools.reference_validator.verify.power_cells import _check_with_geometry
from topomt.dfnd._anchor import _AnchorLookup
from topomt.dfnd.core.probe_regions import Partition
from topomt.dfnd.region_graph import _cell_partitions, _probe_atlas


@dataclass(frozen=True)
class _HullBudget(HullLimits):
    """Allow the molecular study only with a complete triangular proof."""

    max_centers: int = 745
    max_triangular_facets: int = 92

    def __post_init__(self):
        _fixed(self)


@dataclass(frozen=True)
class _PowerBudget(PowerLimits):
    """Bound aggregate work while retaining all per-cell limits."""

    max_atoms: int = 745
    max_total_vertices: int = 24576
    max_edges: int = 40960
    max_clip_steps: int = 655360

    def __post_init__(self):
        _fixed(self)


HULL = _HullBudget()
POWER = _PowerBudget()


@dataclass(frozen=True)
class _StreptavidinHull(_HullBudget):
    """Admit the 901 protein sites and their triangular hull."""

    max_centers: int = 901
    max_triangular_facets: int = 102


@dataclass(frozen=True)
class _StreptavidinPower(_PowerBudget):
    """Retain the per-cell limits and allow all 901 site inventories."""

    max_atoms: int = 901
    max_total_vertices: int = 32768
    max_edges: int = 49152
    max_clip_steps: int = 917504


STP_HULL = _StreptavidinHull()
STP_POWER = _StreptavidinPower()
ROOT = MOLECULAR / '2pk4'
PROFILES = dict(protein='vdw', protein_protor='protor', protein_castp3='castp3_protor')
SELECTIONS = dict(
    deposited='all',
    no_water='molecule_type != "water"',
    **dict.fromkeys(PROFILES, PROTEIN_SELECTION),
)
RECEIPTS = {name: f'topology_{name}_v1.json' for name in SELECTIONS}


def _biotin_control(rows: list[str]) -> dict:
    """Freeze biotin as independent queries using the original PDB row indices."""
    if (
        len(rows) != 1001
        or not all(r.startswith('ATOM  ') for r in rows[:901])
        or not all(r[17:20] == 'BTN' for r in rows[901:917])
        or not all(r[17:20] == 'HOH' for r in rows[917:])
    ):
        raise ValueError('Unexpected 1STP atom axis')
    return dict(
        input_arrays_sha256='98bf8c024640c6a2b996415de9b8ddbaaa8d1bc8f20fcda687164f7a2449a55b',
        positions=[
            dict(
                source_atom_index=i,
                atom_name=rows[i][12:16].strip(),
                position_nm=[
                    str(Fraction(float(rows[i][j : j + 8]) / 10)) for j in (30, 38, 46)
                ],
            )
            for i in range(901, 917)
        ],
    )


def _match_input(model: Model, geometry) -> dict:
    """Check the returned OpenCASTp sites against DFND's pre-call input."""
    ids = [a.source_id for a in model.atoms]
    xyz = np.array([a.center for a in model.atoms], dtype=float)
    radii = np.array([a.radius for a in model.atoms], dtype=float)
    probe = float(model.probe) * 10
    if (
        geometry.solvent_radius != probe
        or not np.array_equal(geometry.atom_indices_map, ids)
        or not np.array_equal(geometry.atom_coordinates, xyz * 10)
        or not np.array_equal(geometry.atom_radii, radii * 10 + probe)
        or not np.array_equal(
            np.unique(geometry.mesh.simplex_atom_indices), np.arange(len(ids))
        )
    ):
        raise ValueError('OpenCASTp changed the matched sites or expanded radii')
    return dict(
        matched_sites=len(ids),
        probe_A=probe,
        spectrum_decimals=int(geometry.spectrum_decimals),
    )


def _covers(model, records):
    """Challenge every extra mouth triangle without using the power skeleton."""
    covers = []
    for row in records:
        free = {tuple(t) for group in row['observed'] for t in group}
        for group in row['reported']:
            for t in group:
                if tuple(t) not in free:
                    n = cover_triangle(model, tuple(t), Fraction(139, 1000))
                    covers.append(dict(triangle=t, leaves=n))
    return covers


def _reverse(topo, reference, proof, assignments):
    """Query the DFND capture at independent exact positions."""
    data = topo.dfnd
    atlas = _probe_atlas(data.network, data.dfn.query.probe_radius, 'rust')
    lookup = _AnchorLookup(data, data.dfn.region_graph, atlas)
    owners = {p['feature_id']: p for p in _parents(topo)}
    expected = {r['region']: owners[r['feature']] for r in assignments}
    by_id = {
        i: expected[r['region_id']] for r in reference['regions'] for i in r['node_ids']
    }
    surface = {i for r in reference['boundary_patches'] for i in r['node_ids']}
    points = [decode_point(v) for v in reference['nodes']]

    def challenge(position, owner):
        hit = lookup.locate(position)
        if (
            hit['fit'] != 'free'
            or hit['component_id'] != owner['component_id']
            or [o['id'] for o in hit['openings']] != owner['opening_ids']
        ):
            raise ArithmeticError('DFND disagrees on a reference position')
        return hit['hull']

    for i, v in enumerate(points):
        if challenge(v, by_id[i]) != ('boundary' if i in surface else 'interior'):
            raise ArithmeticError('Hull membership differs at a reference vertex')
    for a, b in reference['edges']:
        mid = tuple((x + y) / 2 for x, y in zip(points[a], points[b], strict=True))
        challenge(mid, by_id[a])
    excluded = {decode_point(v) for c in proof['cells'] for v in c['vertices']} - set(
        points
    )
    for v in excluded:
        if lookup.locate(v)['access'] != 'excluded':
            raise ArithmeticError('DFND disagrees on an excluded reference vertex')
    return dict(
        free_vertices=len(points),
        boundary_vertices=len(surface),
        excluded_vertices=len(excluded),
        free_midpoints=len(reference['edges']),
    )


def _assignment(topo, lookup, reference):
    """Match every DFND node and face witness by a certified physical bridge."""
    graph = topo.dfnd.dfn.region_graph
    footprints = defaultdict(set)
    patch_ids = defaultdict(set)
    node_counts: Counter = Counter()
    patch_counts: Counter = Counter()
    for node in graph['nodes']:
        region, _, _ = lookup.locate(_xyz(node['witness_nm']))
        footprints[node['component_id']].add(region)
        node_counts[node['component_id']] += 1
    by_patch = {p: o['id'] for o in graph['openings'] for p in o['patch_ids']}
    for patch in graph['patches']:
        hull = patch['on_hull']
        region, opening, _ = lookup.locate(_xyz(patch['witness_nm']), surface=hull)
        for nid in patch['region_ids']:
            if footprints[graph['nodes'][nid]['component_id']] != {region}:
                raise ArithmeticError('Face incidence crosses physical components')
        if hull:
            oid = by_patch[patch['id']]
            patch_ids[oid].add(opening)
            patch_counts[oid] += 1
    expected = {
        r['region_id']: sorted(r['boundary_patch_ids']) for r in reference['regions']
    }
    rows = []
    for parent in _parents(topo):
        cid = parent['component_id']
        (region,) = footprints[cid]
        openings = []
        for oid in parent['opening_ids']:
            (physical,) = patch_ids[oid]
            openings.append(physical)
        if sorted(openings) != expected[region]:
            raise ArithmeticError('DFND and reference opening incidences differ')
        rows.append(
            dict(
                feature=parent['feature_id'],
                region=region,
                openings=sorted(openings),
                node_count=node_counts[cid],
                patch_count=sum(patch_counts[i] for i in parent['opening_ids']),
            )
        )
    if Counter(r['region'] for r in rows) != Counter(expected.keys()):
        raise ArithmeticError('Global region correspondence is not bijective')
    return rows


def _local_dfnd(atlas, carriers):
    """Exercise DFND's local pieces on supplied carriers, outside public detection."""
    faces: Counter = Counter()
    sides = defaultdict(list)
    nodes = 0
    for _, planes, _, pieces in _cell_partitions(atlas, carriers):
        faces.update(planes.keys())
        for _, ports in pieces:
            for port in ports:
                sides[port].append(nodes)
            nodes += 1
    interior = Partition(range(nodes))
    rim = Partition(port for port in sides if faces[port[0]] == 1)
    edges = defaultdict(list)
    for (face, _), incident in sides.items():
        if len(incident) != faces[face]:
            raise ArithmeticError('Incomplete restricted carrier incidence')
        if len(incident) == 2:
            interior.join(*incident)
    for face, count in faces.items():
        if count == 1:
            for edge in combinations(face, 2):
                edges[edge].append(face)
    for edge, adjacent in edges.items():
        for p in atlas.support(edge).pieces:
            for a, b in combinations(adjacent, 2):
                rim.join(
                    (a, atlas.support(a).locate_free(p)),
                    (b, atlas.support(b).locate_free(p)),
                )
    if len(interior.groups()) != 1:
        raise ArithmeticError('Expected one strict region on this carrier union')
    return sorted(sorted({face for face, _ in group}) for group in rim.groups())


def _local(result, net, model, cells, lookup, assignments, water):
    """Keep the same obstacles and select one detector-defined domain at a time."""
    owner = {r['region']: r['feature'] for r in assignments}
    atlas = _probe_atlas(net, model.probe, 'rust')
    # The selections in the pinned PDB are prefixes of the atom axis.
    if list(net.atom_indices_map) != list(range(len(model.atoms))):
        raise ValueError('Local supports require the original contiguous atom axis')
    records = []
    for feature in result.features:
        fid = feature['source_id']
        mesh = result.geometry.mesh
        indices = mesh.simplex_atom_indices[feature['tetrahedron_indices']]
        carriers = sorted(
            tuple(sorted(map(int, result.geometry.atom_indices_map[t])))
            for t in indices
        )
        original = sorted(
            sorted(
                tuple(sorted(map(int, f)))
                for f in result.mouth_atom_triplets(fid, m['id'])
            )
            for m in feature['mouths']
        )
        local = restrict(model, cells, carriers)
        (point,) = local['regions']
        region, _, _ = lookup.locate(point)
        observed = sorted(entry['faces'] for entry in local['openings'])
        trial = _local_dfnd(atlas, carriers)
        if observed != trial:
            raise ArithmeticError(f'Different physical openings on {fid}')
        records.append(
            dict(
                source_id=fid,
                cells=carriers,
                global_feature=owner[region],
                reported=original,
                observed=observed,
                dfnd_on_local_boundary=trial,
                water_indices=sorted(water & {i for row in carriers for i in row}),
            )
        )
    return records


def _analyze(net, model, *, compatible=False):
    from opencastp import analyze  # type: ignore[import-untyped]

    arrays = arrays_digest(net)
    result = analyze(
        net.atom_coords,
        net.atom_radii,
        atom_indices=net.atom_indices_map,
        length_unit='nm',
        probe_radius=float(model.probe),
        pocket_definition='castp3' if compatible else 'literature',
        mouth_measurement_policy='castp3' if compatible else 'signed',
        pi_policy='castp3' if compatible else 'native',
        backend='python',
        workers=1,
    )
    identity = _match_input(model, result.geometry)
    for k in ('pocket_definition', 'mouth_measurement_policy', 'pi_policy'):
        identity[k] = result.execution[k]
    if arrays_digest(net) != arrays:
        raise ValueError('Input arrays changed during OpenCASTp analysis')
    return result, dict(**identity, input_arrays_sha256=arrays)


def _mouth_evidence(case, model, records):
    if case == '1stp':
        return dict(mouth_triangles=face_inventory(model, records))
    return dict(covered_at_1_39_A=_covers(model, records))


def run(preparation: str, *, case: str = '2pk4') -> dict:
    """Recompute one frozen comparison with complete independent topology."""
    if not __debug__:
        raise RuntimeError('Run the public registration checks with assertions enabled')
    if case not in ('2pk4', '1stp') or (case == '1stp' and preparation not in PROFILES):
        raise ValueError('Expected a frozen preparation for this case')
    identity = _opencastp_identity()
    folder_path = MOLECULAR / case
    panel = json.loads((folder_path / 'provider_panel_v1.json').read_text())
    source = _archive_pdb(DATA / 'CASTpFold_server' / f'{case}.zip')
    digest = sha256(source).hexdigest()
    if digest != panel['pdb_sha256']:
        raise ValueError('Frozen molecular frame changed')
    source_rows = atom_axis(source)
    hull: HullLimits
    power: PowerLimits
    if case == '1stp':
        hull, power = STP_HULL, STP_POWER
        cut = _biotin_control(source_rows)
    else:
        hull, power = HULL, POWER
        control = json.loads((folder_path / 'static_panel_v1.json').read_text())
        (cut,) = [c for c in control['ligand']['cuts'] if c['probe_A'] == 1.4]
        if control['pdb_sha256'] != digest:
            raise ValueError('Ligand control uses a different frame')
    with TemporaryDirectory(prefix='topomt-matched-') as folder:
        path = Path(folder) / f'{case}.pdb'
        path.write_bytes(source)
        topo = _capture(path, SELECTIONS[preparation], 'rust')
        if preparation in PROFILES:
            topo = protein_capture(path, topo, PROFILES[preparation], cut)
    data = getattr(topo, 'dfnd')
    net = data.network
    model = _received_model(data, digest).with_center_hull(hull_limits=hull)
    arrays = arrays_digest(net)
    if str(model.probe) != panel['probe_nm'] or (
        preparation == 'deposited' and arrays != panel['input_arrays_sha256']
    ):
        raise ValueError('Frozen steric inputs changed')
    water = {i for i, line in enumerate(source_rows) if line[17:20] == 'HOH'}
    expected = set(range(len(source_rows)))
    if preparation != 'deposited':
        expected -= water
    if preparation in PROFILES:
        expected = {
            i for i, line in enumerate(source_rows) if line.startswith('ATOM  ')
        }
    if list(net.atom_indices_map) != sorted(expected):
        raise ValueError('Capture differs from the intended PDB selection')
    result, mode = _analyze(net, model)
    identity.update(mode)
    proof = propose_weighted(model, limits=power)
    checked, cells = _check_with_geometry(model, proof, limits=power)
    reference = dict(
        regions=checked['n_components'],
        openings=checked['n_boundary_patches'],
        free_vertices=len(checked['nodes']),
        free_edges=len(checked['edges']),
        cell_vertices=sum(len(c['vertices']) for c in cells),
        hull_planes=len(domain_planes(model)),
        model_sha256=model.digest,
        certificate_sha256=record_digest(proof),
        hull_limits=hull.to_record(),
        power_limits=power.to_record(),
    )
    lookup = ReferenceMap(model, checked)
    assignments = _assignment(topo, lookup, checked)
    local = _local(result, net, model, cells, lookup, assignments, water)
    trace = compatibility = None
    if preparation in PROFILES:
        connector = case == '2pk4' and net.radii_model == 'provided'
        trace = protein_trace(
            result, topo, model, lookup, assignments, cut, connector=connector
        )
        other, compatibility = _analyze(net, model, compatible=True)
        other_local = _local(other, net, model, cells, lookup, assignments, water)
        compatibility.update(
            local=other_local,
            protein_trace=protein_trace(
                other, topo, model, lookup, assignments, cut, connector=connector
            ),
            **_mouth_evidence(case, model, other_local),
        )
        if preparation == 'protein_castp3':
            compatibility['archive_matches'] = archive_matches(
                other, source, source_rows, case=case
            )
    row = dict(
        schema=f'topomt.benchlab.{case}-topology/1',
        pdb_sha256=digest,
        preparation=preparation,
        selection=SELECTIONS[preparation],
        radii=PROFILES.get(preparation, 'vdw'),
        radii_nm=net.atom_radii.tolist(),
        coordinates_and_ids_sha256=coordinates_digest(net),
        selected_atoms=len(model.atoms),
        probe_nm=str(model.probe),
        input_arrays_sha256=arrays,
        opencastp=identity,
        reference=reference,
        assignment=assignments,
        checked_nodes=len(data.dfn.region_graph['nodes']),
        checked_face_patches=len(data.dfn.region_graph['patches']),
        local=local,
        **_mouth_evidence(case, model, local),
        reverse_check=_reverse(topo, checked, proof, assignments),
        protein_trace=trace,
        compatibility=compatibility,
    )
    if case == '1stp':
        # Compare the same geometric supports even when the provider changes
        # its local boundary. These indices are PDB coordinate-row indices.
        row['biotin_queries'] = cut['positions']
        row['face_limits'] = [
            dict(triangle=f, limit_A=face_interval(model, f))
            for f in ((98, 710, 858), (846, 848, 865), (846, 854, 865), (848, 854, 865))
        ]
    return row


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('preparation', choices=SELECTIONS)
    parser.add_argument('--case', choices=('2pk4', '1stp'), default='2pk4')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    data = run(args.preparation, case=args.case)
    encoded = json.dumps(data, sort_keys=True, indent=2) + '\n'
    if args.output:
        with args.output.open('x') as out:
            out.write(encoded)
    elif encoded != (MOLECULAR / args.case / RECEIPTS[args.preparation]).read_text():
        raise ArithmeticError('Changed molecular topology receipt')
    print(args.preparation, data['reference'], len(data['local']))
