"""Compare original provider sites against a single prepared DFND capture."""

from hashlib import sha256

import topomt as tpm
from devtools.benchlab.static_molecular_panel import _xyz, clearance, support_overlap
from topomt.dfnd._anchor import _AnchorLookup
from topomt.dfnd.region_graph import _probe_atlas


def atom_axis(source: bytes) -> list[str]:
    """Read an unambiguous single-frame PDB axis in original row order."""
    lines = source.decode().splitlines()
    if sum(line.startswith('MODEL ') for line in lines) > 1:
        raise ValueError('Expected one PDB frame')
    rows = [line for line in lines if line.startswith(('ATOM  ', 'HETATM'))]
    serials = {int(row[6:11]) for row in rows}
    if not rows or len(serials) != len(rows):
        raise ValueError('Expected unique atom serials')
    return rows


def sample_indices(count: int) -> tuple[int, ...]:
    """Take up to three centers from the original order."""
    if count <= 2:
        return tuple(range(count))
    return (0, (count - 1) // 2, count - 1)


def _register_sites(pocket, kind, lookup, model, owners, checked_states):
    geometry = pocket.geometries.get(kind)
    points = geometry.points_nm if geometry is not None else ()
    samples = []
    for index in sample_indices(len(points)):
        position = _xyz(points[index])
        located = lookup.locate(position)
        fit = 'tangent' if located['fit'] == 'contact' else located['fit']
        fid = owners.get(located['component_id'])
        status = (fit, fid is not None, located['hull'] == 'outside')
        sample = dict(
            site_index=index,
            position_nm=list(map(str, position)),
            fit=fit,
            hull=located['hull'],
            feature_id=fid,
            access=located['access'],
        )
        if status not in checked_states:
            reference = clearance(model, [position])
            if reference['fit'] != fit:
                raise ArithmeticError('The indexed and all-atom steric checks differ')
            sample['all_atom_check'] = reference
            checked_states.add(status)
        samples.append(sample)
    return len(points), samples


def compare_probe_sites(pdb, topo, model, parents, backend):
    """Retain provider memberships and independently check sampled sphere centers."""
    data = topo.dfnd
    net, graph = data.network, data.dfn.region_graph
    selection = list(map(int, net.atom_indices_map))
    owners = {row['component_id']: row['feature_id'] for row in parents}
    lookup = _AnchorLookup(data, graph, _probe_atlas(net, model.probe, backend))
    outputs = {}
    for provider, kind, options in (
        (
            'pocketeer',
            'alpha_spheres',
            dict(ignore_hydrogens=False, ignore_hetero=False, ignore_water=False),
        ),
        ('alphaspace2', 'beta_sites', dict(min_vertices=1)),
    ):
        original = tpm.get_provider_output(
            pdb, method=provider, backend='library', selection=selection, **options
        )
        metadata = original.run.metadata
        if metadata['selected_atom_indices'] != selection:
            raise ValueError(f'{provider} changed the selected atom axis')
        if provider == 'pocketeer' and metadata['filtered_input_atom_indices'] != list(
            range(len(selection))
        ):
            raise ValueError('Pocketeer filtered atoms from the matched input')
        (submitted,) = [
            content
            for path, content in original.run.artifacts
            if path.startswith('input/') and path.endswith('.pdb')
        ]
        artifacts = dict(original.run.artifacts)
        scientific_files = (
            ('topomt_masks.json', 'pocketeer_pockets.json')
            if provider == 'pocketeer'
            else ('topomt_snapshot.json',)
        )
        checked_states = set()
        rows = []
        for pocket in original.pockets:
            count, samples = _register_sites(
                pocket, kind, lookup, model, owners, checked_states
            )
            rows.append(
                dict(
                    source_id=pocket.source_id,
                    atom_role=pocket.atom_role,
                    atom_indices=pocket.atom_indices,
                    support_candidates=support_overlap(
                        pocket.atom_indices or (), parents
                    )[:3],
                    site_count=count,
                    sampled_sites=samples,
                )
            )
        outputs[provider] = dict(
            version=metadata['distribution_version'],
            source_sha256=metadata[
                'api_sha256' if provider == 'pocketeer' else 'snapshot_source_sha256'
            ],
            submitted_atom_records_sha256=sha256(
                '\n'.join(atom_axis(submitted)).encode()
            ).hexdigest(),
            scientific_artifacts_sha256={
                name: sha256(artifacts[f'output/{name}']).hexdigest()
                for name in scientific_files
            },
            site_kind=kind,
            options=options,
            rows=rows,
        )
    return outputs
