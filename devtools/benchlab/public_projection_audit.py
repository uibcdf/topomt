"""Audit the registered features against the frozen chamber and wall controls."""

import argparse
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path
from typing import Literal

from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.chamber_lineage_evaluation import _read
from devtools.benchlab.component_scoped_evaluation import REFERENCE as WINDOW_REFERENCE
from devtools.benchlab.four_window_chamber_reference import CASE
from devtools.benchlab.local_exit_reference import ARTIFACTS, model_for
from devtools.benchlab.local_exit_study import _receive
from devtools.benchlab.offset_window import model
from devtools.benchlab.probe_access_volumes import native_result
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.config import DFNDQuery
from topomt.dfnd.data import DFNDData
from topomt.features.Feature2D import Feature2D
from topomt.features.Mouth import Mouth
from topomt.topography.Topography import Topography

WALL_REFERENCE = '974d05a0ddf6dfcdc0027b4b1f88e75a61b3fe4b891537795deab4346e9fce32'
WALL_OBSERVATIONS = 'ace9f188b4ba76ad7ffc8570b05a5bff74306b8882c3fb474c1519e783dbc816'
AUDIT = CASE.parent / 'artifacts' / 'public_projection_audit_v1.json'


def _public(topo: Topography) -> dict:
    dfnd: DFNDData = getattr(topo, 'dfnd')
    graph = dfnd.dfn.region_graph
    assert graph is not None
    families = _check_public(topo, graph)
    regions = {row['component_key']: row for row in graph['components']}
    for feature in topo.values():
        if isinstance(feature, Mouth):
            (parent,) = topo.parents_of(feature.feature_id)
            assert isinstance(parent, Feature2D)
            assert feature.source_id == getattr(feature, 'external_link_key')
            assert getattr(feature, 'parent_component_key') == getattr(
                parent, 'component_key'
            )
            assert feature.feature_id in parent.boundaries
            assert parent.feature_id in feature.surfaces
            continue
        component = regions[getattr(feature, 'component_key')]
        assert feature.source_id == component['component_key']
        assert getattr(feature, 'support_key') == component['support_key']
        assert (
            getattr(feature, 'carrier_support_key') == component['carrier_support_key']
        )
    return dict(
        result_key=dfnd.dfn.parameters['result_key'],
        native_components=len(regions),
        physical_openings=len(graph['openings']),
        boundary_patches=sum(p['on_hull'] for p in graph['patches']),
        registered=dict(families),
    )


def audit(*, backend: Literal['python', 'rust']) -> dict:
    """Replay twelve strict profiles and compare the paired capacity outputs."""
    reference = _read('offset_window_reference_v1.json.gz', WINDOW_REFERENCE)
    chamber = {}
    for state, treatment in reference['states'].items():
        rows = []
        for cut in treatment['cuts']:
            radius = cut['probe_nm']
            source = model(state, radius)
            assert source.digest == cut['hull']['model_sha256']
            network, raw = native_result(source, backend=backend)
            topo = _topography_from_dfnd_result(None, network, raw)
            physical = cut['hull']
            row = _public(topo)
            assert row['native_components'] == physical['regions']
            assert row['physical_openings'] == physical['openings']
            graph = getattr(topo, 'dfnd').dfn.region_graph
            assert sorted(len(c['opening_ids']) for c in graph['components']) == sorted(
                map(len, physical['incidence'].values())
            )
            local = network.get_topography(
                query=DFNDQuery(
                    probe_radius=radius, connectivity_policy='local_capacity'
                ),
                min_size=0,
            )
            compatibility = _topography_from_dfnd_result(None, network, local)
            rows.append(
                dict(
                    probe_nm=radius,
                    strict=row,
                    local_capacity=dict(
                        Counter(f.feature_type for f in compatibility.values())
                    ),
                )
            )
        chamber[state] = rows

    wall_bytes = (ARTIFACTS / 'reference.json').read_bytes()
    observation_bytes = (ARTIFACTS / 'observations.json').read_bytes()
    if (
        sha256(wall_bytes).hexdigest() != WALL_REFERENCE
        or sha256(observation_bytes).hexdigest() != WALL_OBSERVATIONS
    ):
        raise ValueError('The registered wall reference or observation has changed')
    observations = json.loads(observation_bytes)
    assert observations['reference_sha256'] == WALL_REFERENCE
    walls = {}
    for case, records in observations['cases'].items():
        rows = []
        for saved in records:
            probe = saved['probe_A']
            surveyed_model = model_for(case, probe)
            topo, surveyed, public_model = _receive(
                case, probe, backend, surveyed_model
            )
            assert surveyed_model.digest == saved['model_sha256']
            assert public_model.digest == saved['public_model_sha256']
            survey_openings = surveyed.dfn.region_graph['openings']
            assert [o['external_link_key'] for o in survey_openings] == [
                o['external_link_key'] for o in saved['openings']
            ]
            row = _public(topo)
            assert row['physical_openings'] == len(saved['openings'])
            assert row['registered'] == saved['public_features']
            rows.append(
                dict(
                    probe_A=probe,
                    strict=row,
                    local_exits=sum(
                        st['local_exit'] == 'proved' for st in saved['stations']
                    ),
                    stations=len(saved['stations']),
                    same_survey_and_public_model=public_model.digest
                    == surveyed_model.digest,
                )
            )
        walls[case] = rows
    return dict(
        schema='topomt.benchlab.public-projection-audit/1',
        references=dict(
            window=WINDOW_REFERENCE,
            wall=WALL_REFERENCE,
            wall_observations=WALL_OBSERVATIONS,
        ),
        window=chamber,
        walls=walls,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    python = audit(backend='python')
    if python != audit(backend='rust'):
        raise ValueError('The Python and Rust public projection audits differ')
    args.output.write_text(json.dumps(python, indent=1, sort_keys=True) + '\n')
