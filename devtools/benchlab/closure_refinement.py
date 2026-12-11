"""Resolve competing graph events with at most eight extra probe queries."""

from collections.abc import Callable
from math import isfinite

from devtools.benchlab.adaptive_throat import state
from devtools.benchlab.closing_connections import UnresolvedSweep

BUDGET = 8


def _observation(groups, ends):
    members = [i for group, _ in groups for i in group]
    if (
        not 1 <= len(groups) <= 2
        or any(not group for group, _ in groups)
        or len(set(members)) != len(members)
    ):
        return 'unresolved', None
    status = state(groups, ends)
    if status == 'joined' and len(groups) == 1:
        return 'joined', None
    if status == 'separate':
        return 'throat_first', None
    mouths = [set(s) for _, supports in groups for s in supports]
    if status == 'mouth_loss' and len(mouths) == 1:
        survivor = next(i for i, end in enumerate(ends) if mouths[0] <= end)
        return ('mouth_first' if len(groups) == 1 else 'both'), survivor
    return 'unresolved', None


def refine(
    ends: list[set[int]],
    bounds: tuple[float, float],
    lower: list,
    upper: list,
    observe: Callable[[float], list],
) -> dict:
    """Inspect only the unresolved one-region/two-mouth to two-region/one-mouth bracket.

    Observations give the member and mouth supports of each finite group
    in the initial carrier numbering. The caller owns the original selection.
    Only a newly witnessed split with both mouths receives a selected radius.
    """
    lo, hi = bounds
    if not 0 < lo < hi or not isfinite(hi):
        raise ValueError('Expected increasing finite positive radii in nm')
    if len(ends) != 2 or not all(ends) or ends[0] & ends[1]:
        raise ValueError('Expected two disjoint original mouth supports')
    samples: list[dict] = []

    def finish(status):
        return dict(
            status=status,
            bounds=[lo, hi],
            selected=hi if status == 'throat_first' else None,
            samples=samples,
        )

    initial, _ = _observation(lower, ends)
    final, survivor = _observation(upper, ends)
    if initial != 'joined' or final == 'unresolved':
        return finish('unresolved')
    if final != 'both':
        return finish('preserved')
    for _ in range(BUDGET):
        radius = lo + (hi - lo) / 2
        if not lo < radius < hi:
            return finish('precision_limit')
        try:
            groups = observe(radius)
        except UnresolvedSweep:
            groups = []
        status, remaining = _observation(groups, ends)
        if remaining is not None and remaining != survivor:
            status = 'unresolved'
        samples.append(dict(probe_nm=radius, groups=groups, status=status))
        if status == 'unresolved':
            return finish(status)
        if status == 'joined':
            lo = radius
        else:
            hi = radius
            if status != 'both':
                return finish(status)
    return finish('exhausted')
