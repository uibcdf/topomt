"""Qualify one central piece by its direct incidence to separate exterior arms."""

from collections import defaultdict

from devtools.benchlab import throat_volumes as tube
from devtools.benchlab.probe_access_volumes import _sum
from topomt.dfnd.feature_junctions import _fan_incidence


def assess_fan(report: dict, selection: list[str] | None = None) -> dict:
    """Check cut incidence and summarize distinguishable extents.

    A central piece must have no original mouths and meet a different
    one-mouth piece across a blocked portal fragment for every original
    mouth. Original mouths can span several parts of the same piece.
    Unassigned pieces and multiple core supports remain in the evidence.
    Input is one replay of a common physical arrangement. The stage
    evaluates connectivity within a parent and never registers a feature.
    """
    original = set(report['opening_ids'])
    if len(original) < 3:
        return dict(status='insufficient_openings', opening_ids=sorted(original))
    candidates = report['candidates']
    names = sorted(candidates if selection is None else selection)
    portals = {
        int(k): v for k, v in report.get('overlay', {}).get('portals', {}).items()
    }
    results = {n: _fan_incidence(original, candidates[n], portals) for n in names}
    extents = defaultdict(list)
    for name, result in results.items():
        for center in result.get('centers', []):
            extents[tuple(sorted(center['parts']))].append(name)
    if not extents:
        return dict(status='no_extent', candidates=results, extents=[])

    supports = [set(ids) for ids in extents]
    core = set.intersection(*supports)
    possible = set.union(*supports)
    uncertain = possible - core
    summary = dict(
        status='single_extent' if len(supports) == 1 else 'multiple_extents',
        opening_ids=sorted(original),
        candidates=results,
        extents=[
            dict(parts=list(ids), candidates=names)
            for ids, names in sorted(extents.items())
        ],
        common_parts=sorted(core),
        possible_parts=sorted(possible),
        disputed_parts=sorted(uncertain),
    )
    bounds = {
        int(k): tube._interval(v) for k, v in report.get('part_volumes', {}).items()
    }
    if bounds:
        summary['volume_unit'] = report['volume_unit']
        summary['volumes'] = {
            label: tube._save(_sum(bounds[i] for i in ids))
            for label, ids in [
                ('common', core),
                ('possible', possible),
                ('disputed', uncertain),
            ]
        }
    return summary
