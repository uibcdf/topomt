"""Draw checked passages, an enclosed circuit and the supplied Y arms."""

import argparse
from pathlib import Path

from devtools.benchlab import centering_study as study
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.junction_reference import Y, input_profile
from devtools.reference_validator.model import Model, decode_point
from devtools.reference_validator.verify.geometry import segment_is_free

ARCHIVES = {
    'widest': (
        'interior_bound_v1.json.gz',
        '425444c32c2ecf4b07d52ddc56b60295b76c1a4064814fed8bb9e4b77e7b8c1c',
    ),
    'bend': (
        'centering_v1.json.gz',
        'b636bcf199bd1b7fb72d71c07b4e589efc09e482edb016b2bb292c381f0bc2ae',
    ),
    'automatic': (
        'opening_points_v1.json.gz',
        '415a5870053284c07b0547820ac1c98332562283d6506d03929a5b9f9122d40b',
    ),
}
COLORS = {
    'bend': 0x007D78,
    'north': 0x006D77,
    'east': 0xDF7724,
    'west': 0x375BBC,
    'widest': 0x007D78,
    'shortcut': 0xDF7724,
    'circuit': 0x007D78,
}


def paths(case: str) -> tuple[Model, dict]:
    """Read and recheck the saved paths in their original model frame in nm."""
    if case in ARCHIVES:
        name, digest = ARCHIVES[case]
        record = _read(study.tube.CASE / name, digest)
        model = study.bend_model()
        bend = record if case == 'widest' else record['bend']
        if record['length_unit'] != 'nm' or bend['model_sha256'] != model.digest:
            raise ValueError('Different path units or model')
        metrics = (
            bend['trials'][bend['selected']]['metrics']
            if case == 'bend'
            else bend['metrics']
        )
        routes = {'bend': study._path(metrics)}
    elif case == 'helix':
        from devtools.benchlab import helical_receiving as helix

        source = helix.study.receipt()
        model = helix.study.model_for(source, source['profiles'][0])
        saved = helix.archive()
        row = saved['profiles']['1_4']
        if saved['length_unit'] != 'nm' or row['model_sha256'] != model.digest:
            raise ValueError('Different path units or model')
        choices = row['automatic']['trials']
        short = helix.inward(model, study._path(choices['ray_0']['metrics']), 1024)
        routes = {
            'widest': study._path(choices['widest']['metrics']),
            'shortcut': study._path(short['metrics']),
        }
    elif case == 'torus':
        from devtools.benchlab import toroidal_dfn as torus

        _, (model, _) = torus.circuit.inputs()
        record = torus.geometry()
        if record['models'][0] != model.digest:
            raise ValueError('Different circuit model')
        routes = {'circuit': study._path(record['selected'])}
    elif case == 'y':
        model, profile = input_profile(Y)
        pts = {k: decode_point(a['point']) for k, a in profile['anchors'].items()}
        routes = {
            name: [pts['junction'], pts[name]] for name in ('north', 'east', 'west')
        }
    else:
        raise ValueError('Expected bend, automatic, widest, helix, torus or y')
    if not all(
        segment_is_free(model, a, b)
        for path in routes.values()
        for a, b in zip(path, path[1:])
    ):
        raise ValueError('The saved route intersects an expanded atom')
    return model, routes


def scene(case: str):
    """Create a notebook scene with thin display tubes on the original polylines."""
    import molsysviewer as mv

    from molsysviewer_topomt.geometry import EntityRef, SphereGeometry, _points
    from molsysviewer_topomt.integration import register_with_molsysviewer
    from molsysviewer_topomt.render.adapters import add_channel_tube, add_sphere_set

    model, routes = paths(case)
    register_with_molsysviewer()
    pdb_case = {'y': Y, 'helix': 'helical_tube', 'torus': 'toroidal_void'}.get(
        case, study.CASE
    )
    view = mv.new_view(str(study.catalog.PDBS[pdb_case]))
    try:
        view.whole.hide()
        atoms = SphereGeometry(
            _points([a.center for a in model.atoms]),
            tuple(float(a.radius) for a in model.atoms),
            'nm',
            tuple(EntityRef('atom', a.source_id) for a in model.atoms),
        )
        add_sphere_set(
            view,
            atoms,
            color_alpha_spheres=0x95A9BD,
            alpha_alpha_spheres=0.24,
            tag=f'benchlab-{case}-atoms',
        )
        for name, path in routes.items():
            # A common display radius keeps drawing width separate from capacity.
            tube = SphereGeometry(
                _points(path),
                (0.035,) * len(path),
                'nm',
                tuple(EntityRef('path_station', (name, i)) for i in range(len(path))),
            )
            add_channel_tube(
                view,
                tube,
                tube_style='segments',
                smoothing_subdivisions=0,
                colors=[COLORS[name]] * len(path),
                radial_segments=18,
                alpha=1.0,
                tag=f'benchlab-axis-{name}',
                layer_tag=f'benchlab-{case}-axes',
                name={
                    'y': f'Reference arm {name}',
                    'helix': f'Helix {name}',
                    'torus': 'Circuit inside a void',
                }.get(case, f'Refined bend ({case})'),
            )
            if case != 'y':
                # Round the ends of the cylinders without changing any segment.
                add_sphere_set(
                    view,
                    tube,
                    color_alpha_spheres=COLORS[name],
                    alpha_alpha_spheres=1.0,
                    tag=f'benchlab-{name}-joints',
                    layer_tag=f'benchlab-{case}-axes',
                )
        return view
    except Exception:
        view.close()
        raise


if __name__ == '__main__':
    import molsysviewer as mv

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=(*ARCHIVES, 'y', 'helix', 'torus'))
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    viewer = scene(args.case)
    try:
        mv.build_standalone0_html(
            viewer,
            str(args.output),
            title='TopoMT · '
            + {
                'y': 'Reference Y arms',
                'helix': 'Two routes through the helix',
                'torus': 'Circuit inside a void',
            }.get(args.case, 'Refined path through the bend'),
            apply_project_config=False,
            prepare_addons=False,
        )
    finally:
        viewer.close()
