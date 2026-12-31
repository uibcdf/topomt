"""Read caller-assigned local shapes on a current measured partition."""

from collections.abc import Iterable, Mapping
from fractions import Fraction
from numbers import Integral

from topomt import pyunitwizard as puw

from .feature_section_partition import _quantity


def _shape_part_ids(supports: Mapping[str, Iterable[int]]) -> dict[str, set[int]]:
    if not isinstance(supports, Mapping) or supports.keys() - {'cleft', 'groove'}:
        raise ValueError(
            'Shape supports must map cleft or groove to partition part IDs'
        )
    selected: dict[str, set[int]] = {'cleft': set(), 'groove': set()}
    for label, values in supports.items():
        try:
            ids = tuple(values)
        except TypeError as exc:
            raise ValueError(
                'Shape support needs an iterable of partition part IDs'
            ) from exc
        if any(
            isinstance(i, bool) or not isinstance(i, Integral) or i < 0 for i in ids
        ):
            raise ValueError(
                'Shape support needs nonnegative integer partition part IDs'
            )
        selected[label] = set(map(int, ids))
    return selected


def _shape_extents(report, graph, selected):
    parts = report['parts']
    claimed = selected['cleft'] | selected['groove']
    if claimed - parts.keys():
        raise ValueError(
            'Shape support refers to a part outside the verified partition'
        )
    competing = selected['cleft'] & selected['groove']
    cells = {c['tetrahedron_id']: c['atom_indices'] for c in graph['cells']}
    region_atoms = {n['id']: cells[n['tetrahedron_id']] for n in graph['nodes']}
    volumes = {
        i: tuple(
            Fraction(puw.get_value(v, to_unit='nm**3')) for v in row['volume_interval']
        )
        for i, row in parts.items()
    }

    def collect(ids):
        rows = [parts[i] for i in sorted(ids)]
        regions = sorted({r for row in rows for r in row['regions']})
        volume = tuple(sum((volumes[i][k] for i in ids), Fraction()) for k in (0, 1))
        return dict(
            part_ids=sorted(ids),
            opening_ids=sorted({oid for row in rows for oid in row['opening_ids']}),
            region_ids=regions,
            support_atom_indices=sorted({a for r in regions for a in region_atoms[r]}),
            volume_interval=_quantity(volume),
        )

    return dict(
        observations={
            label: collect(ids - competing) for label, ids in selected.items()
        },
        unassigned=collect(parts.keys() - claimed),
        competing=collect(competing),
    )
