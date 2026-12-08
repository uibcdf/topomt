"""Compare a measured feature support with a reference on the same partition."""

from collections.abc import Iterable, Mapping
from fractions import Fraction
from numbers import Integral

from topomt._ackredit import attributed
from topomt._pyunitwizard import pyunitwizard as puw


def _bounds(value):
    if isinstance(value, (tuple, list)):
        if len(value) != 2:
            raise ValueError('A measure interval requires two endpoints')
        low, high = value
    else:
        low = high = value
    if isinstance(low, bool) or isinstance(high, bool):
        raise ValueError('A boolean is not a measure')
    try:
        low, high = Fraction(low), Fraction(high)
    except (TypeError, ValueError, OverflowError, ZeroDivisionError) as exc:
        raise ValueError('Expected finite numeric endpoints') from exc
    if not 0 <= low <= high:
        raise ValueError('Measures require ordered nonnegative bounds')
    return low, high


def _ratio(part, other):
    # The same unknown part occurs in the numerator and denominator.
    if part[0] + other[0] == 0:
        return None
    return part[0] / (part[0] + other[1]), part[1] / (part[1] + other[0])


def _total(intervals):
    lower = upper = Fraction(0)
    for low, high in intervals:
        lower += low
        upper += high
    return lower, upper


def _measure(unit):
    if unit == 'count':
        return 'count'
    if not isinstance(unit, str) or not unit.strip():
        raise ValueError('Supply a spatial unit or count')
    try:
        dimensions = puw.get_dimensionality(puw.unit(unit))
    except (TypeError, ValueError, KeyError, AttributeError, SyntaxError) as exc:
        raise ValueError(f'Unknown spatial unit {unit!r}') from exc
    dimensions = {key: power for key, power in dimensions.items() if power}
    names = {1: 'length', 2: 'area', 3: 'volume'}
    if set(dimensions) != {'[L]'} or dimensions['[L]'] not in names:
        raise ValueError('Expected a length, area or volume unit, or count')
    return names[dimensions['[L]']]


def _primitive_id(value):
    if isinstance(value, Integral) and not isinstance(value, bool):
        return int(value)
    if isinstance(value, str) and value:
        return value
    raise ValueError('A primitive ID must be an integer or a nonempty string')


class FeatureExtentReference:
    """Measure agreement with a spatial reference on disjoint primitives.

    Parameters
    ----------
    partition
        Mapping from primitive ID to its (inside, outside) measures relative
        to the reference. Together the primitives must cover both supports.
        Each measure is a scalar or a pair of enclosing endpoints in the
        declared unit. Rational strings and fractions preserve exact bounds.
    unit
        Common length, area or volume unit of all measures, or 'count' for
        discrete matched elements. Catalogue dimensionality is independent.
    support_key
        Identifier of the source, frame, probe when applicable, and primitive
        namespace. Selections must declare the same key.
    reference_key
        Identifier of the chosen spatial reference on this support.

    Raises
    ------
    ValueError
        A measure, unit, primitive ID or source key is invalid.

    Examples
    --------
    >>> ref = FeatureExtentReference({0: (2, 0), 1: (1, 1)}, unit='nm**2',
    ...                              support_key='frame0/patches', reference_key='aperture')
    >>> ref.compare([0], support_key='frame0/patches')['coverage'][0]
    Fraction(2, 3)
    """

    def __init__(
        self, partition: Mapping, *, unit: str, support_key: str, reference_key: str
    ) -> None:
        if not all(
            isinstance(k, str) and k.strip() for k in (support_key, reference_key)
        ):
            raise ValueError('Supply a support key and a reference key')
        if not isinstance(partition, Mapping):
            raise ValueError('Supply the complete mapping of disjoint primitives')
        self._support_key = support_key
        self._reference_key = reference_key
        self._measure = _measure(unit)
        self._unit = unit
        self._parts = {}
        floor_low = floor_high = Fraction(0)
        for key, values in partition.items():
            key = _primitive_id(key)
            if not isinstance(values, (tuple, list)) or len(values) != 2:
                raise ValueError(
                    'Each primitive requires an inside and an outside measure'
                )
            inside, outside = map(_bounds, values)
            if self._measure == 'count' and any(
                x.denominator != 1 for x in (*inside, *outside)
            ):
                raise ValueError('Count bounds must be integers')
            self._parts[key] = inside, outside
            floor_low += min(inside[0], outside[0])
            floor_high += min(inside[1], outside[1])
        self._floor = floor_low, floor_high

    @attributed('feature_extent')
    def compare(self, selected_ids: Iterable[int | str], *, support_key: str) -> dict:
        """Compare a candidate union with the supplied reference.

        Parameters
        ----------
        selected_ids
            IDs of its primitives, counted once each even if repeated.
        support_key
            Source and primitive namespace of the candidate selection.

        Returns
        -------
        dict
            Rational (lower, upper) bounds on captured, missed, excess and
            symmetric-difference measure in the explicit unit. Coverage and
            purity are dimensionless fractions, undefined (None) when their
            denominators can be zero. Minimum union error is the lowest
            symmetric difference possible on this partition. The result
            retains the selected IDs and the keys of the support and reference.

        Raises
        ------
        ValueError
            The selection has a different support key or an unknown ID.

        Examples
        --------
        >>> result = ref.compare(mouth.patch_ids, support_key=patch_key)  # doctest: +SKIP
        """
        if support_key != self._support_key:
            raise ValueError('The selection and reference have different support keys')
        if isinstance(selected_ids, (str, bytes)):
            raise ValueError('Supply a collection of primitive IDs')
        selected = {_primitive_id(i) for i in selected_ids}
        if not selected <= self._parts.keys():
            raise ValueError('Unknown primitive ID in the selection')
        captured = _total(self._parts[i][0] for i in selected)
        missed = _total(self._parts[i][0] for i in self._parts.keys() - selected)
        excess = _total(self._parts[i][1] for i in selected)
        return dict(
            support_key=support_key,
            reference_key=self._reference_key,
            selected_ids=tuple(i for i in self._parts if i in selected),
            measure=self._measure,
            unit=self._unit,
            captured=captured,
            missed=missed,
            excess=excess,
            symmetric_difference=(missed[0] + excess[0], missed[1] + excess[1]),
            coverage=_ratio(captured, missed),
            purity=_ratio(captured, excess),
            minimum_union_error=self._floor,
        )
