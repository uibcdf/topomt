"""Depth, passage and path-ensemble measurements on a captured strict wet DFN."""

from collections import Counter
from collections.abc import Mapping
from copy import deepcopy
from math import fsum, isclose, isfinite, log
from numbers import Integral, Real
from typing import TYPE_CHECKING, Literal

from topomt._ackredit import attributed, scientific_call

from ._component_graph import bottom_up as _bottom_up
from ._component_walks import sample
from .components import WetComponent
from .mouth_profile import _crossing_kernel, _solve_openings

if TYPE_CHECKING:
    from topomt.topography.Topography import Topography

    from .data import DFNDData


def analyze_component(
    source: 'Topography | DFNDData', component: int | str | WetComponent
) -> 'ComponentAnalysis':
    """Select one finite wet component of a captured shared-face DFN.

    Parameters
    ----------
    source
        A native Topography or its captured DFNDData.
    component
        Strict integer ID, registered wet component or its registry ID. With
        Topography, a registered parent feature ID may also be supplied.

    Returns
    -------
    ComponentAnalysis
        Original region and mouth IDs at the selected frame and probe.

    Raises
    ------
    ValueError
        The source or selection has no unique strict wet graph.

    Examples
    --------
    >>> from topomt.dfnd import analyze_component
    >>> a = analyze_component(topo, channel.feature_id)  # doctest: +SKIP
    >>> tree = a.bottom_up()  # doctest: +SKIP
    """
    from .data import DFNDData

    data = source if isinstance(source, DFNDData) else getattr(source, 'dfnd', None)
    if not isinstance(data, DFNDData) or not data.dfn.region_graph:
        raise ValueError('A captured DFND shared_faces wet graph is required')
    if isinstance(component, Integral) and not isinstance(component, bool):
        return ComponentAnalysis(data, int(component))
    registry = data.dfn.components
    keys = set()
    if (
        isinstance(component, WetComponent)
        and registry.get(component.component_id) is component
    ):
        keys.add(component.component_key)
    if isinstance(component, str):
        registered = registry.get(component)
        if isinstance(registered, WetComponent):
            keys.add(registered.component_key)
        if isinstance(source, Mapping) and component in source:
            feature = source[component]
            if getattr(feature, 'feature_type', None) != 'mouth':
                keys.add(getattr(feature, 'component_key', None))
    keys.discard(None)
    rows = [
        c for c in data.dfn.region_graph['components'] if c['component_key'] in keys
    ]
    if len(rows) != 1:
        raise ValueError(
            'Expected one strict wet component ID or its registered parent feature'
        )
    return ComponentAnalysis(data, rows[0]['id'])


def _id_weights(values, ids):
    # JSON object keys become strings. Reject aliases and ambiguous coercions.
    if not isinstance(values, Mapping):
        raise ValueError('Expected a mapping from IDs to weights')
    converted = {}
    for k, v in values.items():
        if isinstance(k, str) and k.isdecimal() and str(int(k)) == k:
            k = int(k)
        if (
            not isinstance(k, Integral)
            or isinstance(k, bool)
            or k in converted
            or isinstance(v, bool)
            or not isinstance(v, Real)
            or not isfinite(v)
            or v < 0
        ):
            raise ValueError('Expected distinct IDs and finite nonnegative weights')
        converted[int(k)] = float(v)
    if converted.keys() != set(ids):
        raise ValueError('Weights must cover exactly the selected IDs')
    return converted


class ComponentAnalysis:
    """Analyze one original strict wet component at its captured probe and frame.

    Parameters
    ----------
    data : DFNDData
        Captured native query with resolved strict face and seam incidence.
    component_id : int
        Result-local finite wet component ID.

    Examples
    --------
    >>> a = topo.dfnd.analyze_component(1)  # doctest: +SKIP
    >>> exits = a.first_passage()  # doctest: +SKIP
    """

    def __init__(self, data: 'DFNDData', component_id: int) -> None:
        graph = data.dfn.region_graph
        if (
            not isinstance(component_id, Integral)
            or isinstance(component_id, bool)
            or not graph
        ):
            raise ValueError('Expected a strict wet component')
        rows = [c for c in graph['components'] if c['id'] == component_id]
        if len(rows) != 1:
            raise ValueError('Unknown strict wet component')
        self._neighbors: dict[int, Counter[int]]
        self._boundary: dict[int, Counter[int]]
        self._neighbors, self._boundary = _crossing_kernel(graph, rows[0])
        self._identity = dict(
            schema_version='topomt.dfn.component-analysis/1',
            component_id=int(component_id),
            component_key=rows[0]['component_key'],
            result_key=data.dfn.parameters['result_key'],
            probe_radius_nm=data.dfn.query.probe_radius,
            structure_index=getattr(data.input_context, 'structure_index', None),
        )
        self._credit = data.attribution

    @property
    def region_ids(self) -> tuple[int, ...]:
        """Original region IDs in the component."""
        return tuple(sorted(self._neighbors))

    @property
    def mouth_ids(self) -> tuple[int, ...]:
        """Strict opening IDs with absorbing hull patches."""
        return tuple(sorted(self._boundary))

    def _record(self, method, fields):
        return dict(
            **self._identity,
            method=method,
            mouth_ids=list(self.mouth_ids),
            source_attribution=deepcopy(self._credit),
            **fields,
        )

    @attributed('component_analysis')
    def bottom_up(self) -> dict:
        """Return the cumulative nearest-mouth depth tree and its region contacts.

        Returns
        -------
        dict
            Depths in interior hops, a cut per level, plateau contacts and
            region order. All mouth-incident regions have depth zero.
            Enclosed components return an enclosed status and undefined depths.

        Examples
        --------
        >>> cuts = a.bottom_up()['levels']  # doctest: +SKIP
        """
        neighbors = {v: set(links) for v, links in self._neighbors.items()}
        mouths = {v for counts in self._boundary.values() for v in counts}
        return self._record('bottom_up', _bottom_up(neighbors, mouths))

    @attributed('component_analysis')
    def first_passage(self) -> dict:
        """Solve the distance and first-exit probability from each region to each mouth.

        Returns
        -------
        dict
            Opening-to-region fields for uniform jumps among free crossings,
            retaining parallel patches and seams.

        Raises
        ------
        ValueError
            The selected component has no absorbing boundary.
        ArithmeticError
            The solution fails its residual or probability checks.

        Examples
        --------
        >>> fields = a.first_passage()['mouths']  # doctest: +SKIP
        """
        fields = scientific_call(
            'numpy', _solve_openings, self._neighbors, self._boundary
        )
        return self._record(
            'first_passage',
            dict(
                jump_rule='uniform_per_free_crossing',
                mouths={
                    m: {
                        v: dict(distance_hops=d, first_exit_probability=p)
                        for v, (d, p) in field.items()
                    }
                    for m, field in fields.items()
                },
            ),
        )

    @attributed('component_analysis')
    def random_walk(
        self,
        *,
        entry_mouth: int | None = None,
        start_region: int | None = None,
        n_walkers: int = 1000,
        seed: int = 0,
        max_steps: int = 10000,
        keep_paths: bool = False,
    ) -> dict:
        """Sample ordinary absorbing walks on the original wet regions.

        Parameters
        ----------
        entry_mouth, start_region : int, optional
            Specify one. Entry samples uniformly over the mouth's free patches.
        n_walkers, seed, max_steps : int
            Sample size, reproducible integer seed and maximum draws per path.
        keep_paths : bool
            Retain ordered region IDs, exit and termination for every walker.

        Returns
        -------
        dict
            Exit counts, interior-hop histograms, visit counts and terminations.
            All mouths absorb, including the entry. Continued survival at the
            draw budget is censoring.

        Raises
        ------
        ValueError
            Invalid start, budget or absent absorbing boundary.

        Examples
        --------
        >>> walk = a.random_walk(entry_mouth=a.mouth_ids[0], seed=7)  # doctest: +SKIP
        """
        return self._record(
            'random_walk',
            sample(
                self._neighbors,
                self._boundary,
                entry=entry_mouth,
                start=start_region,
                target=None,
                direction='ordinary',
                prune=False,
                n_walkers=n_walkers,
                seed=seed,
                max_steps=max_steps,
                keep_paths=keep_paths,
            ),
        )

    @attributed('component_analysis')
    def fugitive_walk(
        self,
        mouth: int,
        *,
        direction: Literal['uphill', 'downhill'],
        entry_mouth: int | None = None,
        start_region: int | None = None,
        prune_traps: bool = False,
        n_walkers: int = 1000,
        seed: int = 0,
        max_steps: int = 10000,
        keep_paths: bool = False,
    ) -> dict:
        """Sample walks that respect distances to a specified reference mouth.

        Parameters
        ----------
        mouth : int
            Reference opening for the distance field.
        direction : {'uphill', 'downhill'}
            Uphill admits level and outward steps and absorbs at other mouths.
            Downhill admits level and inward steps and absorbs at the reference.
        entry_mouth, start_region : int, optional
            Specify one. Uphill defaults to injection at the reference mouth.
        prune_traps : bool
            Condition the uphill graph and entry patches on exit reachability.
        n_walkers, seed, max_steps : int
            Ensemble size, reproducible seed and draw budget as in random_walk.
        keep_paths : bool
            Retain individual region sequences and terminal outcomes.

        Returns
        -------
        dict
            Walk counts, visit support and hop fields. Unpruned walks stop on
            entry to a set from which every permitted exit is unreachable.

        Raises
        ------
        ValueError
            Invalid entrance, direction, pruning or budget.

        Examples
        --------
        >>> walk = a.fugitive_walk(a.mouth_ids[0], direction='uphill')  # doctest: +SKIP
        """
        if direction not in ('uphill', 'downhill'):
            raise ValueError('Expected uphill or downhill')
        if direction == 'uphill' and entry_mouth is None and start_region is None:
            entry_mouth = mouth
        return self._record(
            'fugitive_walk',
            sample(
                self._neighbors,
                self._boundary,
                entry=entry_mouth,
                start=start_region,
                target=mouth,
                direction=direction,
                prune=prune_traps,
                n_walkers=n_walkers,
                seed=seed,
                max_steps=max_steps,
                keep_paths=keep_paths,
            ),
        )

    def _check_walk(self, walk):
        if (
            not isinstance(walk, Mapping)
            or walk.get('method') not in ('random_walk', 'fugitive_walk')
            or any(walk.get(k) != v for k, v in self._identity.items())
        ):
            raise ValueError('Expected a walk from the same DFN query and component')

    @attributed('component_analysis')
    def occupation_profile(self, walk: dict) -> dict:
        """Normalize counted visits from one identified ensemble of terminated walks.

        Parameters
        ----------
        walk : dict
            Sampled paths from this component or their saved aggregate record.

        Returns
        -------
        dict
            Pooled visit fractions and dimensionless surprisal until exit,
            trapping or censoring. Unobserved regions have undefined surprisal.

        Raises
        ------
        ValueError
            The walk belongs to another component or has no valid visits.

        Examples
        --------
        >>> probabilities = a.occupation_profile(walk)['probabilities']  # doctest: +SKIP
        """
        self._check_walk(walk)
        counts = _id_weights(walk['visits'], self.region_ids)
        total = fsum(counts.values())
        if total <= 0:
            raise ValueError('The walk contains no visits')
        probs = {v: n / total for v, n in counts.items()}
        hits = _id_weights(walk['walkers_visiting'], self.region_ids)
        n_walkers = walk['n_walkers']
        if n_walkers <= 0 or any(
            h > min(n_walkers, counts[v]) for v, h in hits.items()
        ):
            raise ValueError('Inconsistent per-walker visit counts')
        return self._record(
            'occupation_profile',
            dict(
                probabilities=probs,
                ever_visited_probability={v: h / n_walkers for v, h in hits.items()},
                surprisal={v: -log(p) if p else None for v, p in probs.items()},
                total_visits=int(total),
                censored=walk['censored'],
                trapped=walk['trapped'],
                walk_parameters={
                    k: walk[k]
                    for k in (
                        'method',
                        'direction',
                        'reference_mouth',
                        'entry_mouth',
                        'start_region',
                        'pruned',
                        'seed',
                        'n_walkers',
                        'max_steps',
                    )
                },
            ),
        )

    @attributed('component_analysis')
    def equilibrium_profile(
        self, weights: Mapping[int, float], *, reference_region: int | None = None
    ) -> dict:
        """Compute relative configurational free energy from supplied equilibrium weights.

        Parameters
        ----------
        weights : mapping
            One nonnegative dimensionless equilibrium weight per original
            region. Relative disjoint accessible volumes are suitable for a
            uniform hard probe at equilibrium.
        reference_region : int, optional
            Positive-weight reference. Defaults to a region of largest weight.

        Returns
        -------
        dict
            Probabilities and (F_i-F_ref)/(k_B T). A zero weight gives no
            finite relative free energy.

        Raises
        ------
        ValueError
            Incomplete support, invalid weights or zero reference weight.

        Examples
        --------
        >>> energy = a.equilibrium_profile(relative_volumes)  # doctest: +SKIP
        """
        w = _id_weights(weights, self.region_ids)
        ref = (
            max(self.region_ids, key=w.__getitem__)
            if reference_region is None
            else reference_region
        )
        if type(ref) is not int or ref not in w or w[ref] == 0:
            raise ValueError('A positive-weight reference region is required')
        largest = max(w.values())
        norm = fsum(v / largest for v in w.values())
        return self._record(
            'equilibrium_profile',
            dict(
                reference_region=ref,
                measure='supplied_equilibrium_weights',
                probabilities={v: (x / largest) / norm for v, x in w.items()},
                delta_f_over_kbt={
                    v: log(w[ref]) - log(x) if x else None for v, x in w.items()
                },
            ),
        )

    @attributed('maximum_caliber', route='criterion')
    def maximum_caliber(self, walk: dict, *, target: Mapping[int, float]) -> dict:
        """Reweight a completed two-exit path ensemble to specified exit fractions.

        Parameters
        ----------
        walk : dict
            Completely absorbed prior sample from a two-mouth component.
        target : mapping
            Desired fractions for its two exit classes, summing to one.

        Returns
        -------
        dict
            Class multipliers q/p, relative entropy in nats and posterior mean
            interior hops. Conditional path probabilities within each observed
            exit class are preserved.

        Raises
        ------
        ValueError
            Incomplete prior, incompatible source or a positive target with
            zero observed prior support.

        Examples
        --------
        >>> m, n = a.mouth_ids  # doctest: +SKIP
        >>> fit = a.maximum_caliber(walk, target={m: 0.25, n: 0.75})  # doctest: +SKIP
        """
        self._check_walk(walk)
        if walk['trapped'] or walk['censored']:
            raise ValueError(
                'Maximum caliber needs a completely absorbed prior ensemble'
            )
        count = _id_weights(walk['exit_counts'], self.mouth_ids)
        q = _id_weights(target, self.mouth_ids)
        n = walk['n_walkers']
        if (
            len(q) != 2
            or n <= 0
            or fsum(count.values()) != n
            or not isclose(fsum(q.values()), 1, rel_tol=0, abs_tol=1e-12)
        ):
            raise ValueError(
                'Expected two normalized exit classes and a complete prior'
            )
        p = {k: v / n for k, v in count.items()}
        if any(q[k] > 0 and p[k] == 0 for k in q):
            raise ValueError('A positive target exit has zero prior support')
        multipliers = {k: q[k] / p[k] if p[k] else None for k in q}
        means = {}
        for key, histogram in walk['exit_lengths_hops'].items():
            mouth = int(key)
            if mouth not in count or sum(histogram.values()) != count[mouth]:
                raise ValueError('Exit durations do not match the prior counts')
            means[mouth] = (
                fsum(int(hops) * number for hops, number in histogram.items())
                / count[mouth]
                if count[mouth]
                else None
            )
        if means.keys() != q.keys():
            raise ValueError('Every exit class requires a duration record')
        return self._record(
            'maximum_caliber',
            dict(
                prior=p,
                target=q,
                path_multipliers=multipliers,
                conditional_mean_hops={k: means[k] if q[k] else None for k in q},
                posterior_mean_hops=fsum(q[k] * means[k] for k in q if q[k]),
                relative_entropy_nats=fsum(
                    q[k] * (log(q[k]) - log(p[k])) for k in q if q[k]
                ),
                prior_walk={
                    k: walk[k]
                    for k in (
                        'method',
                        'direction',
                        'reference_mouth',
                        'entry_mouth',
                        'start_region',
                        'pruned',
                        'n_walkers',
                        'seed',
                        'max_steps',
                    )
                },
            ),
        )
