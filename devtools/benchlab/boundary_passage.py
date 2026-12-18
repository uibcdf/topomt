"""Read passage between selected parts of a finite strict DFND boundary."""

from collections.abc import Iterable

from topomt._ackredit import attributed
from topomt.dfnd.boundary_passage import _patch_passage
from topomt.dfnd.data import DFNDData


@attributed('component_analysis')
def boundary_passage(
    data: DFNDData, side_a: Iterable[int], side_b: Iterable[int]
) -> dict:
    """Find common finite owners of two sets of free hull patches.

    Parameters
    ----------
    data
        One strict, finite shared-face query.
    side_a, side_b
        Disjoint sets of free hull patch IDs from this query. Supply every
        qualifying patch to test entire sides. An empty set denotes a side
        with no selected free support. Two sides can share an opening.

    Returns
    -------
    dict
        Endpoint incidences, common component IDs and status for precisely
        these sets. A connected pair may have many possible routes.

    Raises
    ------
    ValueError
        Missing strict geometry, overlapping selections or invalid support.
    """
    return _patch_passage(data, side_a, side_b)
