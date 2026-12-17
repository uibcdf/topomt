"""Track the joint partition of top-face anchors in a growing finite slab."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, pairwise

from devtools.benchlab.face_join import _atlas, _Barrier, _face, _Path, _top_anchors
from devtools.benchlab.slab_exits import SlabExits
from devtools.reference_validator.model import Model, scalar
from devtools.reference_validator.power_contracts import bounding_box
from topomt.dfnd.core.probe_regions import Partition


def _pairs(groups):
    return {pair for group in groups for pair in combinations(group, 2)}


def _events(trials):
    events = []
    for left, right in pairwise(trials):
        before, after = left['groups'], right['groups']
        if before == after:
            continue
        old, new = _pairs(before), _pairs(after)
        if not old < new:
            raise ArithmeticError('Growing a slab separated previously joined anchors')
        events.append(
            dict(
                separate_nm=left['depth_nm'],
                connected_nm=right['depth_nm'],
                before=before,
                after=after,
                pairs=[list(p) for p in sorted(new - old)],
            )
        )
    return events


class FaceSweep:
    """Follow one anchor per free piece on a rectangular upper face.

    Parameters
    ----------
    model
        Convex domain and hard spheres in nm. Only the slab grows.
    """

    def __init__(self, model: Model):
        self.model = model
        bounds = bounding_box(model)
        self.top = bounds.upper[2]
        self.height = self.top - bounds.lower[2]
        atlas = _atlas(model)
        self.anchors = _top_anchors(atlas, _face(model, bounds, atlas))
        self.paths = {}
        self.barriers: dict[tuple[int, F], _Barrier] = {}
        for i, j in combinations(range(len(self.anchors)), 2):
            a, b = self.anchors[i], self.anchors[j]
            self.paths[i, j] = _Path(model, a, b)
            plane = _Barrier.midplane(a, b)
            if plane not in self.barriers:
                self.barriers[plane] = _Barrier(atlas, bounds, a, b)
        self._slab: SlabExits | None = None

    def partition(self, depth: F) -> dict:
        """Prove all memberships at one depth in nm, sharing paths and separators."""
        depth = scalar(depth)
        if not 0 <= depth <= self.height:
            raise ValueError('Unexpected slab depth')
        floor = self.top - depth
        groups = Partition(range(len(self.anchors)))
        paths = []
        if depth:
            for (i, j), path in self.paths.items():
                if path.clear(floor):
                    groups.join(i, j)
                    paths.append([i, j])
        parts = sorted(sorted(g) for g in groups.groups())
        method = 'face' if not depth else 'paths'
        cuts = []
        if depth and len(parts) > 1:
            separate: set[tuple[int, int]] = set()
            for (axis, level), barrier in self.barriers.items():
                if barrier.covered(floor):
                    cuts.append([axis, str(level)])
                    separate.update(
                        (i, j)
                        for i, j in self.paths
                        if (self.anchors[i][axis] - level)
                        * (self.anchors[j][axis] - level)
                        < 0
                    )
            joined = _pairs(parts)
            if separate & joined:
                raise ArithmeticError('A path crossed a complete separator')
            method = 'paths_and_cuts' if paths else 'cuts'
            if len(joined) + len(separate) != len(self.paths):
                # One spatial partition resolves every undecided pair together.
                if self._slab is None:
                    self._slab = SlabExits(self.model)
                labels = self._slab.above(dict(enumerate(self.anchors)), floor)
                members = defaultdict(list)
                for i in range(len(self.anchors)):
                    members[labels[i]].append(i)
                parts = sorted(members.values())
                spatial = _pairs(parts)
                if not joined <= spatial or separate & spatial:
                    raise ArithmeticError('Inconsistent spatial partition')
                method = 'slab'
        return dict(
            depth_nm=str(depth), groups=parts, paths=paths, cuts=cuts, method=method
        )

    def search(self, width: F, *, max_steps: int = 48) -> dict:
        """Bracket changes to the partition without imposing an order inside a bracket.

        Parameters
        ----------
        width
            Maximum depth interval in nm.
        max_steps
            Maximum number of bisections along each refinement branch.

        Returns
        -------
        dict
            Sampled partitions, pairs gained in each interval and pairs
            still separate in the complete domain. A resolved interval
            can contain more than one physical transition.
        """
        width = scalar(width)
        if width <= 0 or type(max_steps) is not int or max_steps < 0:
            raise ValueError('Expected positive width and a nonnegative step budget')
        samples = {F(0): self.partition(F(0))}
        pending = [(F(0), self.height, 0)]
        while pending:
            lo, hi, steps = pending.pop()
            groups = samples[lo]['groups']
            # A path in a shallower slab survives at every greater depth.
            if len(groups) <= 1 or (hi in samples and samples[hi]['groups'] == groups):
                continue
            if hi - lo <= width or steps == max_steps:
                if hi not in samples:
                    samples[hi] = self.partition(hi)
                continue
            mid = (lo + hi) / 2
            samples[mid] = self.partition(mid)
            pending.extend(((mid, hi, steps + 1), (lo, mid, steps + 1)))
        trials = [samples[h] for h in sorted(samples)]
        events = _events(trials)
        resolved = all(
            F(e['connected_nm']) - F(e['separate_nm']) <= width for e in events
        )
        missing = set(self.paths) - _pairs(trials[-1]['groups'])
        return dict(
            status='resolved' if resolved else 'unresolved',
            trials=trials,
            events=events,
            disconnected=[list(p) for p in sorted(missing)],
        )
