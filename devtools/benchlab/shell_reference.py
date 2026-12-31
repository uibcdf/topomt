"""Probe filtration on a checked, equal-radius power complex in the center hull."""

from collections import defaultdict
from dataclasses import replace
from fractions import Fraction as F
from math import ceil, floor

from devtools.benchlab.shell_proposal import propose
from devtools.reference_validator.model import Model, decode_point, point, record_digest
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.edge_volume import _closest
from devtools.reference_validator.verify.geometry import _squared, point_is_free
from devtools.reference_validator.verify.power_cells import _parts


def bracket(q: F, radius: F) -> tuple[float, float]:
    """Enclose a critical probe in Å strictly, including an exact decimal tie."""
    d = _sqrt(q, 96)
    scale = 10**6
    lo = ceil((d.lower - radius) * 10 * scale) - 1
    hi = floor((d.upper - radius) * 10 * scale) + 1
    return lo / scale, hi / scale


class Shell:
    """Reuse one verified skeleton only for larger probes with identical site radii.

    Each cell's owner stays nearest throughout the cell. The probe adds a
    common constant to all power functions, so no polytope moves. A vertex
    survives when its squared distance exceeds the threshold. A whole edge
    survives when its nearest point to the owner passes the same test.
    """

    def __init__(self, model: Model):
        if len({a.radius for a in model.atoms}) != 1:
            raise ValueError('Shell filtration requires uniform atomic radii')
        self.radius = model.atoms[0].radius
        self.model = model
        self.base = (self.radius + model.probe) ** 2
        proof = propose(model)
        checked = CheckedTopology(model, proof).result
        self.proof_sha256 = record_digest(proof)
        self.points = [decode_point(v) for v in checked['nodes']]
        ids = {v: i for i, v in enumerate(self.points)}
        atoms = {a.source_id: a.center for a in model.atoms}
        self.vertices: dict[int, F] = {}
        self.owners: dict[int, set[int]] = defaultdict(set)
        self.edges: dict[tuple[int, int], F] = {}
        for cell in proof['cells']:
            owner = atoms[cell['atom_id']]
            positions = [decode_point(v) for v in cell.get('vertices', [])]
            for i in cell.get('free_vertices', []):
                v = positions[i]
                self.owners[ids[v]].add(cell['atom_id'])
                q = _squared(owner, v)
                if self.vertices.setdefault(ids[v], q) != q:
                    raise ArithmeticError('Inconsistent vertex clearance')
            for i, j in cell.get('free_edges', []):
                a, b = positions[i], positions[j]
                q = _squared(owner, _closest(owner, a, b))
                if self.edges.setdefault((ids[a], ids[b]), q) != q:
                    raise ArithmeticError('Inconsistent edge clearance')
        self.planes = domain_planes(model)
        self.faces: dict[int, set[int]] = defaultdict(set)
        cells = {cell['atom_id']: cell for cell in proof['cells']}
        for patch in checked['boundary_patches']:
            for support in patch['face_supports']:
                cell = cells[support['atom_id']]
                for i in support['local_free_vertex_ids']:
                    node = ids[decode_point(cell['vertices'][i])]
                    self.faces[node].add(support['domain_plane_index'])
        self.surface = {
            (a, b): q
            for (a, b), q in self.edges.items()
            if self.faces.get(a, set()) & self.faces.get(b, set())
        }
        if sorted(self.edges) != [tuple(e) for e in checked['edges']] or self.slice(
            self.base
        ) != (proof['components'], proof['boundary_components']):
            raise ArithmeticError('Filtration did not reproduce checked base topology')
        if not self.faces:
            raise ValueError('Start below the last aperture closure')
        self.seal2 = max(self.vertices[i] for i in self.faces)
        self.loss2 = max(self.vertices.values())

    def slice(self, q: F) -> tuple[list[list[int]], list[list[int]]]:
        """Return full and boundary components at squared exclusion radius in nm²."""
        if q < self.base:
            raise ValueError('Threshold below the verified base')
        ids = sorted(i for i, v in self.vertices.items() if v > q)
        full = _parts(ids, [e for e, v in self.edges.items() if v > q])
        patches = _parts(
            [i for i in ids if i in self.faces],
            [e for e, v in self.surface.items() if v > q],
        )
        return full, patches

    def transitions(self) -> list[tuple[F, int, int]]:
        """Return all net changes of aperture count with equal thresholds grouped."""
        # Descend from the sealed state. Insert all simultaneous vertices
        # before joining edges. Report the reverse, increasing-probe order.
        births = defaultdict(list)
        joins = defaultdict(list)
        for i in self.faces:
            births[self.vertices[i]].append(i)
        for edge, q in self.surface.items():
            joins[q].append(edge)
        parents: dict[int, int] = {}

        def root(i):
            while parents[i] != i:
                parents[i] = parents[parents[i]]
                i = parents[i]
            return i

        count = 0
        result = []
        for q in sorted(births.keys() | joins.keys(), reverse=True):
            above = count
            for i in births[q]:
                parents[i] = i
                count += 1
            for a, b in joins[q]:
                i, j = root(a), root(b)
                if i != j:
                    parents[i] = j
                    count -= 1
            if above != count:
                result.append((q, count, above))
        return result[::-1]


def probe_nm(model: Model, probe: float) -> F:
    """Reproduce unit conversion before freezing a binary64 query."""
    if model.interpretation == 'received_binary64_nm':
        from topomt import pyunitwizard as puw

        return F(puw.get_value(puw.quantity(probe, 'angstroms'), to_unit='nm'))
    return F(str(probe)) / 10


def sections(shell: Shell, model: Model, probes: list[float]) -> list[dict]:
    """Record connected openings and exact containment across increasing probes."""
    if model != shell.model or probes != sorted(set(probes)):
        raise ValueError('Expected the checked model and strictly increasing probes')
    previous: dict[int, int] = {}
    cuts: list[dict] = []
    for probe in probes:
        nm = probe_nm(model, probe)
        q = (shell.radius + nm) ** 2
        regions, patches = shell.slice(q)
        if len(regions) > 1:
            raise ValueError('More than one region requires explicit patch attribution')
        links = []
        openings = []
        for nodes in patches:
            if cuts:
                # The full path within the new patch is free at the earlier cut.
                # Mapping individual vertices must give a single predecessor.
                (index,) = {previous[i] for i in nodes}
                links.append(index)
            best = max(nodes, key=shell.vertices.__getitem__)
            openings.append(
                dict(
                    planes=sorted(set().union(*(shell.faces[i] for i in nodes))),
                    witness_nm=list(map(str, shell.points[best])),
                )
            )
        previous = {v: i for i, g in enumerate(patches) for v in g}
        # A cell with a strict free point has a free vertex. Each center is
        # in its own full-dimensional cell. A segment from the center to a
        # nearby free interior point therefore crosses an exposed wall patch.
        sites = sorted({a for g in regions for i in g for a in shell.owners[i]})
        cuts.append(
            dict(
                probe_A=probe,
                probe_nm=str(nm),
                origin_free=point_is_free(replace(model, probe=nm), point((0, 0, 0))),
                regions=len(regions),
                openings=openings,
                previous_opening_indices=links,
                wall_sites=sites,
            )
        )
    return cuts
