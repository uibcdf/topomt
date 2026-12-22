//! Exact clipped power cells for the DFND development benchmark.

use num_bigint::{BigInt, Sign};
use num_integer::Integer;
use num_traits::{One, Signed, Zero};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap};
mod atlas;
mod planar;
mod support;

// Cartesian coordinates are (X/W, Y/W, Z/W), with positive W and primitive
// integer coefficients. A Cartesian plane is nx*x + ny*y + nz*z <= offset.
type Point = [BigInt; 4];
type Plane = [BigInt; 4];
type Faces = Vec<Vec<Point>>;
type Skeleton = (Vec<Point>, Vec<(usize, usize)>);

fn evaluate(plane: &Plane, p: &Point) -> BigInt {
    &plane[0] * &p[0] + &plane[1] * &p[1] + &plane[2] * &p[2] - &plane[3] * &p[3]
}

fn intersection(a: &Point, b: &Point, u: &BigInt, v: &BigInt) -> Point {
    // u and v have opposite signs. The plane is exactly zero on u*B - v*A.
    primitive(std::array::from_fn(|i| u * &b[i] - v * &a[i]))
}

fn primitive(mut p: Point) -> Point {
    if p[3].is_one() {
        return p;
    }
    let mut divisor = p.iter().fold(BigInt::zero(), |g, n| g.gcd(n));
    if p[3].is_negative() {
        divisor = -divisor;
    }
    if !divisor.is_one() {
        for x in &mut p {
            *x /= &divisor;
        }
    }
    p
}

fn coord_cmp(a: &Point, b: &Point, i: usize) -> Ordering {
    if a[3] == b[3] {
        a[i].cmp(&b[i])
    } else {
        (&a[i] * &b[3]).cmp(&(&b[i] * &a[3]))
    }
}

fn left_turn(a: &Point, b: &Point, c: &Point, i: usize, j: usize) -> bool {
    let dx = &b[i] * &a[3] - &a[i] * &b[3];
    let dy = &b[j] * &a[3] - &a[j] * &b[3];
    dx * (&c[j] * &a[3] - &a[j] * &c[3]) > dy * (&c[i] * &a[3] - &a[i] * &c[3])
}

fn section_polygon(points: &[Point], mut ordered: Vec<usize>, plane: &Plane) -> Vec<usize> {
    if ordered.len() < 3 {
        ordered.sort_unstable_by(|&a, &b| points[a].cmp(&points[b]));
        return ordered;
    }
    let omit = (0..3).max_by_key(|&axis| plane[axis].abs()).unwrap();
    let i = (omit + 1) % 3;
    let j = (omit + 2) % 3;
    ordered.sort_unstable_by(|&a, &b| {
        let (a, b) = (&points[a], &points[b]);
        coord_cmp(a, b, i)
            .then_with(|| coord_cmp(a, b, j))
            .then_with(|| a.cmp(b))
    });
    fn half(
        points: &[Point],
        order: impl Iterator<Item = usize>,
        i: usize,
        j: usize,
    ) -> Vec<usize> {
        let mut hull = Vec::new();
        for id in order {
            while hull.len() >= 2
                && !left_turn(
                    &points[hull[hull.len() - 2]],
                    &points[hull[hull.len() - 1]],
                    &points[id],
                    i,
                    j,
                )
            {
                hull.pop();
            }
            hull.push(id);
        }
        hull.pop();
        hull
    }
    let mut boundary = half(points, ordered.iter().copied(), i, j);
    boundary.extend(half(points, ordered.into_iter().rev(), i, j));
    boundary
}

fn append_distinct(polygon: &mut Vec<Point>, p: &Point) {
    if !polygon.contains(p) {
        polygon.push(p.clone());
    }
}

fn crosses(a: &BigInt, b: &BigInt) -> bool {
    matches!(
        (a.sign(), b.sign()),
        (Sign::Minus, Sign::Plus) | (Sign::Plus, Sign::Minus)
    )
}

fn cut_polygon(faces: &mut Faces, plane: &Plane) {
    let polygon = &faces[0];
    let values: Vec<_> = polygon.iter().map(|p| evaluate(plane, p)).collect();
    if values.iter().all(|h| !h.is_positive()) {
        return;
    }
    let mut retained = Vec::new();
    let mut a = polygon.len() - 1;
    for b in 0..polygon.len() {
        if crosses(&values[a], &values[b]) {
            append_distinct(
                &mut retained,
                &intersection(&polygon[a], &polygon[b], &values[a], &values[b]),
            );
        }
        if !values[b].is_positive() {
            append_distinct(&mut retained, &polygon[b]);
        }
        a = b;
    }
    faces.clear();
    if !retained.is_empty() {
        faces.push(retained);
    }
}

struct SpatialCell {
    points: Vec<Point>,
    faces: Vec<Vec<usize>>,
}

impl SpatialCell {
    fn new(domain: &[Vec<Point>]) -> Self {
        let mut points = Vec::new();
        let mut known = HashMap::new();
        let faces = domain
            .iter()
            .map(|face| {
                face.iter()
                    .map(|p| {
                        *known.entry(p).or_insert_with(|| {
                            let id = points.len();
                            points.push(p.clone());
                            id
                        })
                    })
                    .collect()
            })
            .collect();
        Self { points, faces }
    }

    fn cut(
        &mut self,
        plane: &Plane,
        mut intersect: impl FnMut(&Point, &Point, &BigInt, &BigInt) -> Point,
    ) {
        let mut values = vec![None; self.points.len()];
        for &id in self.faces.iter().flatten() {
            values[id].get_or_insert_with(|| evaluate(plane, &self.points[id]));
        }
        if values.iter().flatten().all(|h| !h.is_positive()) {
            return;
        }
        if values.iter().flatten().all(|h| h.is_positive()) {
            self.faces.clear();
            return;
        }

        let mut retained = Vec::new();
        // Seed the cap with exact contacts. Even after a degenerate cut,
        // distinct edges that produce the same point must share its ID.
        let mut section: Vec<usize> = values
            .iter()
            .enumerate()
            .filter_map(|(i, h)| h.as_ref().is_some_and(BigInt::is_zero).then_some(i))
            .collect();
        let mut intersections = HashMap::new();
        for face in &self.faces {
            let mut polygon = Vec::new();
            let mut a = *face.last().unwrap();
            for &b in face {
                let u = values[a].as_ref().unwrap();
                let v = values[b].as_ref().unwrap();
                if crosses(u, v) {
                    let edge = (a.min(b), a.max(b));
                    let id = *intersections.entry(edge).or_insert_with(|| {
                        let p = intersect(&self.points[a], &self.points[b], u, v);
                        if let Some(&id) = section.iter().find(|&&i| self.points[i] == p) {
                            return id;
                        }
                        let id = self.points.len();
                        self.points.push(p);
                        section.push(id);
                        id
                    });
                    if !polygon.contains(&id) {
                        polygon.push(id);
                    }
                }
                if !v.is_positive() && !polygon.contains(&b) {
                    polygon.push(b);
                }
                a = b;
            }
            if !polygon.is_empty() {
                retained.push(polygon);
            }
        }
        if !section.is_empty() {
            retained.push(section_polygon(&self.points, section, plane));
        }
        self.faces = retained;
        if self.points.len() > 2 * self.faces.iter().map(Vec::len).sum::<usize>() {
            self.points = Self::retain_points(&self.points, &mut self.faces);
        }
    }

    fn retain_points(points: &[Point], faces: &mut [Vec<usize>]) -> Vec<Point> {
        let mut indices = vec![None; points.len()];
        let mut used = Vec::new();
        for id in faces.iter_mut().flatten() {
            *id = *indices[*id].get_or_insert_with(|| {
                let new_id = used.len();
                used.push(points[*id].clone());
                new_id
            });
        }
        used
    }

    fn skeleton(mut self) -> Skeleton {
        let points = Self::retain_points(&self.points, &mut self.faces);
        let mut edges = BTreeSet::new();
        for face in &self.faces {
            let mut previous = *face.last().unwrap();
            for &current in face {
                if previous != current {
                    edges.insert((previous.min(current), previous.max(current)));
                }
                previous = current;
            }
        }
        (points, edges.into_iter().collect())
    }
}

fn facets(corners: &[Point], spatial: bool) -> Faces {
    if !spatial {
        return vec![corners.to_vec()];
    }
    (0..4)
        .map(|omit| {
            corners
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != omit)
                .map(|(_, x)| x.clone())
                .collect()
        })
        .collect()
}

fn clip_owner(domain: &[Vec<Point>], cuts: &[Plane], spatial: bool) -> Skeleton {
    if spatial {
        let mut cell = SpatialCell::new(domain);
        for plane in cuts {
            cell.cut(plane, intersection);
            if cell.faces.is_empty() {
                return (vec![], vec![]);
            }
        }
        return cell.skeleton();
    }
    let mut cell = domain.to_vec();
    for plane in cuts {
        cut_polygon(&mut cell, plane);
        if cell.is_empty() {
            return (vec![], vec![]);
        }
    }
    let mut indices = BTreeMap::new();
    let mut edges = BTreeSet::new();
    for face in &cell {
        let ids: Vec<_> = face
            .iter()
            .map(|p| {
                let index = indices.len();
                *indices.entry(p).or_insert(index)
            })
            .collect();
        let mut previous = *ids.last().unwrap();
        for current in ids {
            if previous != current {
                edges.insert((previous.min(current), previous.max(current)));
            }
            previous = current;
        }
    }
    let mut vertices = vec![[0, 0, 0, 1].map(BigInt::from); indices.len()];
    for (p, i) in indices {
        vertices[i] = p.clone();
    }
    (vertices, edges.into_iter().collect())
}

fn check_domain(corners: &[Point], spatial: bool) -> PyResult<()> {
    if corners.is_empty()
        || (spatial && corners.len() != 4)
        || corners.iter().any(|p| !p[3].is_positive())
    {
        return Err(PyValueError::new_err("Expected homogeneous points with positive denominator and four corners for a spatial cell"));
    }
    Ok(())
}

#[pyfunction]
fn clipped_skeletons(
    py: Python<'_>,
    corners: Vec<Point>,
    cuts: Vec<Vec<Plane>>,
    spatial: bool,
) -> PyResult<Vec<Skeleton>> {
    check_domain(&corners, spatial)?;
    Ok(py.detach(move || {
        let domain = facets(&corners, spatial);
        cuts.iter()
            .map(|planes| clip_owner(&domain, planes, spatial))
            .collect()
    }))
}

#[pyfunction]
fn free_skeleton(
    py: Python<'_>,
    corners: Vec<Point>,
    cuts: Vec<Vec<Plane>>,
    sites: Vec<Point>,
    spatial: bool,
) -> PyResult<support::FreeSkeleton> {
    check_domain(&corners, spatial)?;
    if cuts.len() != sites.len() || sites.iter().any(|s| s[3].is_negative()) {
        return Err(PyValueError::new_err(
            "Expected one center and nonnegative squared radius per owner",
        ));
    }
    Ok(py.detach(move || support::free_skeleton(&corners, &cuts, &sites, spatial)))
}

#[pymodule]
fn _dfn_clip(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("ABI_VERSION", 1)?;
    m.add_class::<atlas::AtomFrame>()?;
    m.add_function(wrap_pyfunction!(clipped_skeletons, m)?)?;
    m.add_function(wrap_pyfunction!(free_skeleton, m)?)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn point(x: i64, y: i64, z: i64, w: i64) -> Point {
        [x.into(), y.into(), z.into(), w.into()]
    }

    #[test]
    fn free_segments_keep_tangency_blocked_and_merge_a_clear_edge() {
        let site = point(0, 0, 0, 1); // center and squared radius
        for (height, expected) in [(9, 2), (10, 2), (11, 1)] {
            let corners = vec![point(-19, height, 0, 10), point(21, height, 0, 10)];
            let (vertices, _, labels) =
                support::free_skeleton(&corners, &[vec![]], std::slice::from_ref(&site), false);
            let reps: BTreeSet<_> = labels.iter().map(|(_, r)| *r).collect();
            assert_eq!(labels.len(), 2);
            assert_eq!(reps.len(), expected);
            if expected == 1 {
                assert!(vertices[*reps.first().unwrap()][0].is_negative());
            }
        }
    }

    #[test]
    fn free_skeleton_keeps_an_isolated_vertex_and_excludes_contact() {
        let corners = vec![point(0, 0, 0, 1), point(3, 0, 0, 1)];
        let (_, _, labels) =
            support::free_skeleton(&corners, &[vec![]], &[point(0, 0, 0, 9)], false);
        assert!(labels.is_empty());
        let (_, _, labels) =
            support::free_skeleton(&corners, &[vec![]], &[point(0, 0, 0, 4)], false);
        assert_eq!(labels.len(), 1);
    }

    #[test]
    fn exact_edge_intersection_and_reversed_orientation() {
        let ends = vec![point(0, 0, 0, 1), point(1, 0, 0, 1)];
        let cut = point(3, 0, 0, 1);
        for corners in [ends.clone(), ends.into_iter().rev().collect()] {
            let (mut vertices, edges) = clip_owner(&[corners], std::slice::from_ref(&cut), false);
            vertices.sort();
            assert_eq!(vertices, vec![point(0, 0, 0, 1), point(1, 0, 0, 3)]);
            assert_eq!(edges.len(), 1);
        }
    }

    #[test]
    fn two_owners_share_one_rational_vertex_and_use_cartesian_witness_order() {
        // Along y=2, both atoms (at x=0 and x=2) are below the free interval.
        // The left endpoint 4/5 has a larger raw numerator than the midpoint 1.
        let corners = [point(4, 10, 0, 5), point(7, 8, 0, 4)];
        let sites = [point(0, 0, 0, 1), point(2, 0, 0, 1)];
        let cuts = [vec![point(1, 0, 0, 1)], vec![point(-1, 0, 0, -1)]];
        let (points, cells, labels) = support::free_skeleton(&corners, &cuts, &sites, false);
        assert_eq!(points.len(), 3);
        assert_eq!(cells[0][1], cells[1][0]);
        assert_eq!(points[cells[0][1]], point(1, 2, 0, 1));
        assert_eq!(labels.len(), 3);
        assert!(labels.iter().all(|(_, id)| points[*id] == corners[0]));
    }

    #[test]
    fn planar_cuts_retain_tangent_edge_then_singleton() {
        let corners = vec![point(0, 0, 0, 1), point(3, 0, 0, 1), point(0, 4, 0, 1)];
        let domain = vec![corners];
        let edge = point(0, 1, 0, 0);
        let (vertices, edges) = clip_owner(&domain, std::slice::from_ref(&edge), false);
        assert_eq!((vertices.len(), edges.len()), (2, 1));
        assert_eq!(
            clip_owner(&domain, &[edge, point(1, 0, 0, 0)], false),
            (vec![point(0, 0, 0, 1)], vec![])
        );
    }

    #[test]
    fn spatial_cut_constructs_each_crossed_edge_only_once() {
        let corners = [
            point(0, 0, 0, 1),
            point(1, 0, 0, 1),
            point(0, 1, 0, 1),
            point(0, 0, 1, 1),
        ];
        let mut cell = SpatialCell::new(&facets(&corners, true));
        let mut constructions = Vec::new();
        cell.cut(&point(2, 0, 0, 1), |a, b, u, v| {
            let p = intersection(a, b, u, v);
            constructions.push(p.clone());
            p
        });
        constructions.sort();
        assert_eq!(
            constructions,
            [point(1, 0, 0, 2), point(1, 0, 1, 2), point(1, 1, 0, 2)]
        );
        let mut cap: Vec<_> = cell
            .faces
            .last()
            .unwrap()
            .iter()
            .map(|&i| cell.points[i].clone())
            .collect();
        cap.sort();
        assert_eq!(cap, constructions);
    }

    #[test]
    fn tetrahedron_can_collapse_to_a_point_or_be_empty() {
        let corners = vec![
            point(0, 0, 0, 1),
            point(1, 0, 0, 1),
            point(0, 1, 0, 1),
            point(0, 0, 1, 1),
        ];
        let faces = facets(&corners, true);
        let (vertices, edges) = clip_owner(&faces, &[point(1, 1, 1, 0)], true);
        assert_eq!(vertices, vec![point(0, 0, 0, 1)]);
        assert!(edges.is_empty());
        assert!(clip_owner(&faces, &[point(1, 1, 1, -1)], true).0.is_empty());
    }

    #[test]
    fn successive_spatial_cuts_retain_existing_rational_vertices_in_order() {
        let corners = [
            point(0, 0, 0, 1),
            point(1, 0, 0, 1),
            point(0, 1, 0, 1),
            point(0, 0, 1, 1),
        ];
        let cuts = [
            point(2, 0, 0, 1),
            point(0, 0, 1, 0),
            point(-2, 0, 0, -1),
            point(0, 3, 0, 1),
        ];
        assert_eq!(
            clip_owner(&facets(&corners, true), &cuts, true),
            (vec![point(1, 0, 0, 2), point(3, 2, 0, 6)], vec![(0, 1)])
        );
    }
}
