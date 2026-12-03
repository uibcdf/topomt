"""Rebuild the tetrahedron separator pilot from the TopoMT checkout.

The scalar model uses nm and strict clearance. Human-facing probe values use Å.
"""

import argparse
import json
import random
import sqlite3
from collections.abc import Iterable, Iterator
from contextlib import closing
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from itertools import chain, combinations
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Optional

import pyunitwizard as puw

import topomt as tpm
from devtools.benchlab.tetrahedron_connectivity import (
    Point,
    _difference,
    _dot,
    _power,
    count_regions,
    pair_covers_section,
)
from devtools.reference_validator.model import (
    Atom,
    Model,
    Tetrahedron,
    decode_point,
    encode_point,
    point,
    scalar,
)
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify import verify
from devtools.reference_validator.verify.geometry import point_is_free
from devtools.reference_validator.verify.polytope import _cross, _evaluate
from devtools.reference_validator.verify.power_cells import _parts

Triangle = tuple[Point, Point, Point]


@dataclass(frozen=True)
class Case:
    name: str
    assignment: str
    pdb_or_control: str
    probe_angstrom: float
    serials: tuple[int, ...]
    model: Model


def profile(
    model: Model, vertices: tuple[int, ...]
) -> tuple[
    int,
    dict[tuple[int, ...], tuple[frozenset[Point], ...]],
    dict[Point, int],
    list[Point],
]:
    """Restrict the checked spatial power graph separately to each face and edge."""
    result = verify(model, topology_certificate(model))
    nodes = [decode_point(p) for p in result['nodes']]
    edges = result['edges']
    regions = {
        nodes[i]: n for n, r in enumerate(result['regions']) for i in r['node_ids']
    }
    faces = {}
    face_nodes = {}
    for plane in domain_planes(model):
        face = tuple(
            k
            for k, p in zip(vertices, model.domain.vertices)
            if _evaluate(plane, p) == 0
        )
        face_nodes[face] = {i for i, p in enumerate(nodes) if _evaluate(plane, p) == 0}
    supports = dict(face_nodes)
    for first, second in combinations(face_nodes, 2):
        edge = tuple(sorted(set(first) & set(second)))
        supports[edge] = face_nodes[first] & face_nodes[second]
    for key, ids in sorted(supports.items()):
        parts = _parts(sorted(ids), [(a, b) for a, b in edges if a in ids and b in ids])
        faces[key] = tuple(frozenset(nodes[i] for i in g) for g in parts)
        assert all(len({regions[p] for p in group}) == 1 for group in faces[key])
    return (
        result['n_components'],
        faces,
        regions,
        [decode_point(r['representative']) for r in result['regions']],
    )


def lens_on_edge(
    a: Atom, b: Atom, c: Point, d: Point, probe: Fraction
) -> Optional[tuple[Fraction, Point]]:
    """Find an interior point of segment cd covered by both expanded balls."""
    direction = _difference(d, c)
    length_sq = _dot(direction, direction)

    def at(t):
        return point([start + t * v for start, v in zip(c, direction)])

    def score(t):
        x = at(t)
        return max(_power(x, atom, probe) for atom in (a, b))

    delta_c = _power(c, a, probe) - _power(c, b, probe)
    delta_d = _power(d, a, probe) - _power(d, b, probe)
    candidates = {Fraction(0), Fraction(1)}
    for atom in (a, b):
        candidates.add(_dot(_difference(atom.center, c), direction) / length_sq)
    if delta_c != delta_d:
        candidates.add(delta_c / (delta_c - delta_d))
    value, t = min((score(t), t) for t in candidates if 0 <= t <= 1)
    if value > 0 or (value == 0 and t in (0, 1)):
        return None
    # A strict overlap at an endpoint extends to an interior rational witness.
    if t in (0, 1):
        step = Fraction(1, 2) if t == 0 else Fraction(-1, 2)
        while score(t + step) > 0:
            step /= 2
        t += step
    return t, at(t)


def interior_ball_hit(
    atom: Atom, u: Point, v: Point, probe: Fraction
) -> Optional[Point]:
    """Return a rational point in the segment interior and the closed ball, if one exists."""
    direction = _difference(v, u)
    t = _dot(_difference(atom.center, u), direction) / _dot(direction, direction)
    t = min(Fraction(1), max(Fraction(0), t))

    def at(s):
        return point([x + s * d for x, d in zip(u, direction)])

    power = _power(at(t), atom, probe)
    if power > 0 or (power == 0 and t in (0, 1)):
        return None
    if t in (0, 1):
        step = Fraction(1, 2) if t == 0 else Fraction(-1, 2)
        while _power(at(t + step), atom, probe) > 0:
            step /= 2
        t += step
    return at(t)


def vertex_barriers(case: Case) -> list[tuple[int, int, int, int, Triangle]]:
    """Find triangular sections covered entirely by a single vertex ball."""
    rows = []
    ids = case.serials
    atoms = {a.source_id: a for a in case.model.atoms}
    for center in ids:
        a = atoms[center]
        others = tuple(i for i in ids if i != center)
        for corner in others:
            u, v = (i for i in others if i != corner)
            qa = atoms[corner].center
            left = interior_ball_hit(a, qa, atoms[u].center, case.model.probe)
            right = interior_ball_hit(a, qa, atoms[v].center, case.model.probe)
            if left is not None and right is not None:
                triangle = (a.center, left, right)
                assert all(_power(x, a, case.model.probe) <= 0 for x in triangle)
                rows.append((center, corner, u, v, triangle))
    return rows


def encoded(value: object) -> str:
    return json.dumps(value, separators=(',', ':'))


def serials(vertices: Iterable[int]) -> str:
    return '-'.join(map(str, vertices))


def systems() -> Iterator[Case]:
    for name, probes in [
        ('separated_gates', (1.0, 1.4)),
        ('parallel_passages', (1.0, 1.4)),
        ('regular_tetrahedron', (1.2, 1.4, 1.7)),
    ]:
        path = Path(tpm.systems[name][name + '.pdb'])
        digest = sha256(path.read_bytes()).hexdigest()
        for p in probes:
            top = tpm.get_topography(
                str(path),
                method='dfnd',
                probe_radius=puw.quantity(p, 'angstroms'),
                epsilon='0.000001 angstroms',
                min_size=0,
                transit_policy='with_connectors',
                gate_intrusion_policy='flag_only',
                dry_adjacency='face',
                residence_tolerance='0 angstroms',
                permeability_tolerance='0 angstroms',
            )
            xyz = puw.get_value(top.input_context.coordinates, to_unit='nm')
            radii = puw.get_value(top.input_context.radii, to_unit='nm')
            probe = scalar(float(top.dfnd.raw['parameters']['query']['probe_radius']))
            atoms = tuple(
                Atom(i, point(row.tolist()), scalar(float(r)))
                for i, (row, r) in enumerate(zip(xyz, radii, strict=True), 1)
            )
            flat = 0
            for row in top.dfnd.raw['tetrahedra']:
                ids = tuple(sorted(i + 1 for i in row['local_atom_indices']))
                try:
                    tet = Tetrahedron(tuple(atoms[i - 1].center for i in ids))
                except ValueError as exc:
                    if str(exc) != 'Degenerate tetrahedral domain':
                        raise
                    flat += 1
                    continue
                model = Model(
                    atoms, probe, tet, digest, interpretation='received_binary64_nm'
                )
                yield Case(name, 'PDB vdW', path.name, p, ids, model)
            print(name, p, 'flat rows', flat, flush=True)
    controls = {
        'isolated_B': [(0, -2, 0), (0, 2, 0), (-8, 0, 2), (8, 0, 2)],
        'offset_B': [(0, -2, 0), (0, 2, 0), (-8, 0, 2), (12, 0, 2)],
        'detour': [(0, 0, 0), (0, 0, 6), (-8, 3, 0), (8, 3, 0)],
        'six_regions': [(7, 0, 0), (0, 7, 0), (0, 0, 7), (3, 3, 3)],
    }
    for name, coordinates in controls.items():
        xyz = tuple(point([Fraction(x, 10) for x in row]) for row in coordinates)
        for assignment, radii in [('C4', (170,) * 4), ('CNOS', (170, 155, 152, 180))]:
            atoms = tuple(
                Atom(i, x, Fraction(r, 1000))
                for i, (x, r) in enumerate(zip(xyz, radii), 1)
            )
            source = sha256(encoded([coordinates, radii]).encode()).hexdigest()
            for integer in (100, 140):
                m = Model(atoms, Fraction(integer, 1000), Tetrahedron(xyz), source)
                yield Case(
                    name,
                    assignment,
                    'analytic control in angstroms',
                    integer / 100,
                    (1, 2, 3, 4),
                    m,
                )


def holdout() -> Iterator[Case]:
    """Draw 100 noncoplanar, mixed-radius tetrahedra after defining the rules."""
    rng = random.Random(320516)
    seen = 0
    while seen < 100:
        xyz = [
            tuple(rng.randint(-7, 7) for _ in range(2)) + (rng.randint(-3, 3),)
            for _ in range(4)
        ]
        points = tuple(point([Fraction(x, 10) for x in v]) for v in xyz)
        try:
            domain = Tetrahedron(points)
        except ValueError as exc:
            if str(exc) != 'Degenerate tetrahedral domain':
                raise
            continue
        radii = [170, 155, 152, 180]
        rng.shuffle(radii)
        p = rng.choice([100, 140, 180])
        atoms = tuple(
            Atom(i + 1, c, Fraction(r, 1000))
            for i, (c, r) in enumerate(zip(points, radii, strict=True))
        )
        source = sha256(encoded([xyz, radii]).encode()).hexdigest()
        model = Model(atoms, Fraction(p, 1000), domain, source)
        seen += 1
        yield Case(
            f'holdout_{seen:03d}',
            'mixed',
            'seeded random holdout',
            p / 100,
            (1, 2, 3, 4),
            model,
        )


def segment_covered_by_pair(
    left: Point, right: Point, a: Atom, b: Atom, p: Fraction
) -> bool:
    """Check every point of a segment by splitting at the affine equal-power point."""
    pa, qa = _power(left, a, p), _power(left, b, p)
    pb, qb = _power(right, a, p), _power(right, b, p)
    if min(pa, qa) > 0 or min(pb, qb) > 0:
        return False
    delta_l, delta_r = pa - qa, pb - qb
    if delta_l * delta_r >= 0:
        return True
    t = delta_l / (delta_l - delta_r)
    x = point([u + t * (v - u) for u, v in zip(left, right)])
    return _power(x, a, p) <= 0


def barrier_cuts(
    case: Case,
) -> list[tuple[tuple[int, int], tuple[int, ...], Fraction, str, bool, Triangle]]:
    """Test midpoint and common-ball candidates for each pair of opposite edges."""
    m, ids = case.model, case.serials
    atoms = {a.source_id: a for a in m.atoms}
    rows = []
    for pair in combinations(ids, 2):
        opposite = tuple(k for k in ids if k not in pair)
        a, b, c, d = [atoms[k] for k in (*pair, *opposite)]
        ts = {Fraction(1, 2): 'midpoint'}
        hit = lens_on_edge(a, b, c.center, d.center, m.probe)
        if hit:
            t, _ = hit
            ts[t] = 'both' if t in ts else 'lens'
        for t, definition in ts.items():
            x = point([u + t * (v - u) for u, v in zip(c.center, d.center)])
            triangle = (a.center, b.center, x)
            covered = all(
                segment_covered_by_pair(triangle[i - 1], triangle[i], a, b, m.probe)
                for i in range(3)
            )
            assert covered == pair_covers_section(m, triangle, (a, b))
            if definition in ('both', 'lens'):
                assert covered
            rows.append((pair, opposite, t, definition, covered, triangle))
    return rows


def sign(plane_triangle: Triangle, x: Point) -> int:
    a, b, c = plane_triangle
    height = _dot(_cross(_difference(b, a), _difference(c, a)), _difference(x, a))
    return (height > 0) - (height < 0)


def edge_witnesses(case: Case) -> list[Point]:
    # A finite independent search supplies positive witnesses only. Failure
    # to find one leaves the corresponding chamber unqualified.
    v = case.model.domain.vertices
    pts = set()
    for a, b in combinations(v, 2):
        for k in range(1, 16):
            t = Fraction(k, 16)
            pts.add(point([x + t * (y - x) for x, y in zip(a, b)]))
    pts.add(point([sum(c) / 4 for c in zip(*v)]))
    return [x for x in pts if point_is_free(case.model, x)]


SCHEMA = """
CREATE TABLE metadata(key TEXT PRIMARY KEY,value TEXT NOT NULL);
CREATE TABLE cell(id INTEGER PRIMARY KEY,system TEXT,radii TEXT,source TEXT,probe_angstrom REAL,
    vertices TEXT,model_sha256 TEXT,model_nm TEXT,n_regions INTEGER,count_rule TEXT,
    bits_edges_faces_residence TEXT,edge_intervals TEXT,patches_per_face TEXT,
    pair_lower_bound INTEGER, separator_lower_bound INTEGER, UNIQUE(system,radii,probe_angstrom,vertices));
CREATE TABLE region(cell_id INTEGER REFERENCES cell,region_id INTEGER,representative_nm TEXT, independent_witness_nm TEXT, side_vector TEXT,
    PRIMARY KEY(cell_id,region_id));
CREATE TABLE piece(cell_id INTEGER REFERENCES cell,dimension INTEGER,vertices TEXT,piece_id INTEGER,
    witness_nm TEXT,region_id INTEGER,PRIMARY KEY(cell_id,dimension,vertices,piece_id),
    FOREIGN KEY(cell_id,region_id) REFERENCES region(cell_id,region_id));
CREATE TABLE edge_to_face(cell_id INTEGER,edge TEXT,interval_id INTEGER,face TEXT,patch_id INTEGER,
    PRIMARY KEY(cell_id,edge,interval_id,face));
CREATE TABLE face_or_edge(cell_id INTEGER REFERENCES cell,dimension INTEGER,vertices TEXT,piece_count INTEGER,
    PRIMARY KEY(cell_id,dimension,vertices));
CREATE TABLE cut(cell_id INTEGER REFERENCES cell,pair TEXT,opposite TEXT,t_fraction TEXT,selection TEXT,
    covered INTEGER,witness_negative_nm TEXT,witness_positive_nm TEXT,
    PRIMARY KEY(cell_id,pair,t_fraction));
CREATE TABLE separator(cell_id INTEGER REFERENCES cell,ordinal INTEGER,kind TEXT,owners TEXT,section_nm TEXT,
    PRIMARY KEY(cell_id,ordinal));
CREATE VIEW cohorts AS SELECT *, CASE WHEN source='seeded random holdout' THEN 'holdout' ELSE 'benchlab' END AS cohort FROM cell;
CREATE VIEW face_to_region AS SELECT c.system,c.radii,c.probe_angstrom,c.vertices AS tetrahedron,
    p.vertices AS face,p.piece_id AS patch,p.region_id,p.witness_nm
    FROM piece p JOIN cell c ON c.id=p.cell_id WHERE p.dimension=2;
"""


def _add_case(db: sqlite3.Connection, cell_id: int, case: Case) -> None:
    ids = case.serials
    n, supports, region_of, representatives = profile(case.model, ids)
    n_fast, route = count_regions(case.model)
    assert n_fast == n
    keys2, keys3 = list(combinations(ids, 2)), list(combinations(ids, 3))
    edge_counts = [len(supports[k]) for k in keys2]
    face_counts = [len(supports[k]) for k in keys3]
    bits = ''.join('1' if c else '0' for c in edge_counts + face_counts + [n])
    cuts = barrier_cuts(case)
    witnesses = edge_witnesses(case)
    planes = [triangle for pair, opp, t, kind, covered, triangle in cuts if covered]
    pair_bounds = {tuple(sign(triangle, x) for triangle in planes) for x in witnesses}
    sections = [
        ('pair', serials(pair), triangle)
        for pair, opp, t, kind, covered, triangle in cuts
        if covered
    ]
    sections.extend(
        ('vertex', str(center), triangle)
        for center, corner, u, v, triangle in vertex_barriers(case)
    )
    all_planes = [triangle for kind, owners, triangle in sections]

    def side_vector(x: Point) -> tuple[int, ...]:
        return tuple(sign(triangle, x) for triangle in all_planes)

    patterns: dict[tuple[int, ...], Point] = {}
    for x in sorted(witnesses):
        patterns.setdefault(side_vector(x), x)
    assert all(0 not in signs for signs in patterns)
    assert len(pair_bounds) <= len(patterns) <= n
    region_signs: list[set[tuple[int, ...]]] = [set() for _ in range(n)]
    for x, r in region_of.items():
        region_signs[r].add(side_vector(x))
    assert all(len(group) == 1 for group in region_signs)
    if len(patterns) == n:
        assert {next(iter(group)) for group in region_signs} == set(patterns)
    db.execute(
        'INSERT INTO cell VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)',
        (
            cell_id,
            case.name,
            case.assignment,
            case.pdb_or_control,
            case.probe_angstrom,
            serials(ids),
            case.model.digest,
            encoded(case.model.to_record()),
            n,
            route,
            bits,
            encoded(edge_counts),
            encoded(face_counts),
            len(pair_bounds),
            len(patterns),
        ),
    )
    for order, (kind, owners, tri) in enumerate(sections, 1):
        db.execute(
            'INSERT INTO separator VALUES(?,?,?,?,?)',
            (cell_id, order, kind, owners, encoded([encode_point(x) for x in tri])),
        )
    for r, x in enumerate(representatives, 1):
        vector = next(iter(region_signs[r - 1]))
        witness = patterns.get(vector) if len(patterns) == n else None
        db.execute(
            'INSERT INTO region VALUES(?,?,?,?,?)',
            (
                cell_id,
                r,
                encoded(encode_point(x)),
                encoded(encode_point(witness)) if witness is not None else None,
                encoded(vector),
            ),
        )
    for key, groups in supports.items():
        db.execute(
            'INSERT INTO face_or_edge VALUES(?,?,?,?)',
            (cell_id, len(key) - 1, serials(key), len(groups)),
        )
        for idx, g in enumerate(groups, 1):
            x = min(g)
            db.execute(
                'INSERT INTO piece VALUES(?,?,?,?,?,?)',
                (
                    cell_id,
                    len(key) - 1,
                    serials(key),
                    idx,
                    encoded(encode_point(x)),
                    region_of[x] + 1,
                ),
            )
            if len(key) == 2:
                for face in keys3:
                    if set(key) <= set(face):
                        matches = [
                            j for j, fp in enumerate(supports[face], 1) if x in fp
                        ]
                        assert len(matches) == 1
                        db.execute(
                            'INSERT INTO edge_to_face VALUES(?,?,?,?,?)',
                            (cell_id, serials(key), idx, serials(face), matches[0]),
                        )
    for pair, opp, t, kind, covered, triangle in cuts:
        values = {sign(triangle, x): x for x in sorted(witnesses)} if covered else {}
        db.execute(
            'INSERT INTO cut VALUES(?,?,?,?,?,?,?,?)',
            (
                cell_id,
                serials(pair),
                serials(opp),
                str(t),
                kind,
                int(covered),
                encoded(encode_point(values[-1])) if -1 in values else None,
                encoded(encode_point(values[1])) if 1 in values else None,
            ),
        )


def _populate(db: sqlite3.Connection) -> None:
    db.execute('PRAGMA foreign_keys=ON')
    db.executescript(SCHEMA)
    db.executemany(
        'INSERT INTO metadata VALUES (?,?)',
        [
            (
                'model',
                'Strict positive clearance for the probe center. Coordinates, atom radii and probes in model_nm use exact rational nm.',
            ),
            (
                'ordering',
                'Edges and faces ordered lexicographically by source IDs; bits concatenate six edges, four faces, residence. Patch IDs are local to their face and profile.',
            ),
            (
                'scope',
                'All nondegenerate rows of the three named native PDB meshes at the stored probes. parallel_passages has three flat rows at each probe. Four additional analytic controls.',
            ),
            (
                'cuts',
                'Each directed atomic pair is tested at the midpoint of its opposite edge and at a common-lens point if available. Each vertex ball is also tested against the two opposite-face edges meeting at each of the three other vertices. Distinct populated sign vectors certify a lower bound. The witness search uses edge sixteenths and the centroid.',
            ),
            (
                'side_vectors',
                'Components, line intervals and face patches use local IDs. Separator ordinal gives the plane order; sign uses the normal (b-a) cross (c-a) in section_nm. The reference patch projection checks each free spatial node. A closed face has no patch rows.',
            ),
            (
                'reference',
                'Verified all-atom clipped power topology. The checked spatial graph is restricted to each single face and edge separately.',
            ),
        ],
    )
    for cell_id, case in enumerate(chain(systems(), holdout()), 1):
        _add_case(db, cell_id, case)
    db.execute(
        'INSERT INTO metadata VALUES(?,?)',
        (
            'holdout',
            'Independent 100 isolated tetrahedra. Python random.Random(320516), integer coordinates in Å, mixed C/N/O/S radii permuted, probes 1.0/1.4/1.8 Å. Excludes flat draws.',
        ),
    )
    for row in db.execute("""SELECT c.system,c.radii,c.probe_angstrom,f.vertices,count(*) FROM cell c
        JOIN face_or_edge f ON c.id=f.cell_id WHERE f.dimension=2
        GROUP BY 1,2,3,4 HAVING count(*)>1"""):
        system, radii, p, side, _ = row
        cells = db.execute(
            'SELECT c.id FROM cell c JOIN face_or_edge f ON c.id=f.cell_id WHERE c.system=? AND c.radii=? AND c.probe_angstrom=? AND f.dimension=2 AND f.vertices=?',
            (system, radii, p, side),
        ).fetchall()
        patches = [
            db.execute(
                'SELECT witness_nm FROM piece WHERE cell_id=? AND dimension=2 AND vertices=? ORDER BY witness_nm',
                (idx, side),
            ).fetchall()
            for (idx,) in cells
        ]
        assert all(v == patches[0] for v in patches)
    if db.execute('PRAGMA integrity_check').fetchall() != [('ok',)]:
        raise ValueError('SQLite integrity check failed')
    if db.execute('PRAGMA foreign_key_check').fetchall():
        raise ValueError('Broken catalog references')
    db.commit()
    print(
        'Cohort | Profiles | Reference splits | Pair detections | Combined detections'
    )
    for row in db.execute("""
        SELECT cohort, count(*), sum(n_regions > 1), sum(pair_lower_bound > 1),
               sum(separator_lower_bound > 1)
        FROM cohorts GROUP BY cohort ORDER BY cohort
    """):
        print(*row, sep=' | ')


def build(output: Path) -> None:
    """Publish a complete replay to a new path after checking every profile."""
    if output.exists():
        raise FileExistsError(output)
    with TemporaryDirectory(dir=output.parent) as work:
        staged = Path(work) / 'tetrahedra.sqlite3'
        with closing(sqlite3.connect(staged)) as db:
            _populate(db)
        output.hardlink_to(staged)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='new SQLite file for the replay')
    args = parser.parse_args()
    build(args.output)
