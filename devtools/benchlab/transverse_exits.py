"""Find the physical exits connected to a route station in its own plane."""

from fractions import Fraction as F
from itertools import combinations

from devtools.reference_validator.model import Model, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.geometry import point_is_free
from devtools.reference_validator.verify.polytope import _evaluate
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import ProbeAtlas, _cap, along, dot, sub


def _polygon(model, origin, normal):
    # Every hull edge is a chord. Extra chord intersections lie inside
    # the convex section and disappear when its perimeter is ordered.
    heights = {p: dot(normal, sub(p, origin)) for p in model.domain.vertices}
    cuts = {p for p, d in heights.items() if not d}
    for (a, u), (b, v) in combinations(heights.items(), 2):
        if u * v < 0:
            cuts.add(along(a, b, u / (u - v)))
    polygon = _cap(cuts, normal)
    if len(polygon) < 3:
        raise ValueError('Expected a full planar section')
    return polygon


@attributed('geometry', route='benchlab', retain=False)
def section(model: Model, stations: dict[str, tuple], normal: tuple) -> dict:
    """Match interior stations and free perimeter intervals by planar connectivity.

    Parameters
    ----------
    model
        Convex observation domain, atom centers, radii and probe in nm.
    stations
        Named, strictly free interior points in the same plane, in nm.
    normal
        Nonzero normal to that plane. Its length is immaterial.

    Returns
    -------
    dict
        Piece witnesses, station membership and a witness for every connected
        free interval of every polygon edge. Piece indices are local to the cut.

    Raises
    ------
    ValueError
        A station is obstructed, on the boundary or outside the plane, or
        the supplied geometry fails to define a section.
    """
    n = point(normal)
    if not stations or not any(n):
        raise ValueError('A station and nonzero normal are required')
    points = {key: point(p) for key, p in stations.items()}
    origin = next(iter(points.values()))
    planes = domain_planes(model)
    for p in points.values():
        if dot(n, sub(p, origin)) or any(_evaluate(h, p) >= 0 for h in planes):
            raise ValueError('Expected coplanar interior stations')
        if not point_is_free(model, p):
            raise ValueError('Obstructed station')

    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )

    def scaled(p):
        return tuple(F(x) * atlas.scale for x in p)

    polygon = tuple(scaled(p) for p in _polygon(model, origin, n))
    face = atlas.polygon(polygon)
    index = {w: i for i, w in enumerate(face.pieces)}
    members = {k: index[face.locate(scaled(p))] for k, p in points.items()}
    boundary = []
    for i, (a, b) in enumerate(zip(polygon, polygon[1:] + polygon[:1], strict=True)):
        # Each free edge interval lies in one planar piece, even if a path
        # to the station must turn. Two intervals can share that piece.
        for p in atlas.polygon((a, b)).pieces:
            boundary.append(
                dict(
                    edge=i, piece=index[face.locate(p)], point_nm=atlas.witnesses_nm(p)
                )
            )
    return dict(
        pieces=[atlas.witnesses_nm(p) for p in face.pieces],
        stations=members,
        boundary=boundary,
    )
