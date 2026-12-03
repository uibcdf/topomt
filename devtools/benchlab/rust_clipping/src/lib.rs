//! Exact clipped power cells for the DFND development benchmark.

use num_bigint::{BigInt, Sign};
use num_integer::Integer;
use num_traits::{One, Signed, Zero};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap};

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
    let mut p: Point = std::array::from_fn(|i| u * &b[i] - v * &a[i]);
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
    (&a[i] * &b[3]).cmp(&(&b[i] * &a[3]))
}

fn left_turn(a: &Point, b: &Point, c: &Point, i: usize, j: usize) -> bool {
    let dx = &b[i] * &a[3] - &a[i] * &b[3];
    let dy = &b[j] * &a[3] - &a[j] * &b[3];
    dx * (&c[j] * &a[3] - &a[j] * &c[3]) > dy * (&c[i] * &a[3] - &a[i] * &c[3])
}

fn section_polygon(points: BTreeSet<Point>, plane: &Plane) -> Vec<Point> {
    let mut ordered: Vec<_> = points.into_iter().collect();
    if ordered.len() < 3 {
        return ordered;
    }
    let omit = (0..3).max_by_key(|&axis| plane[axis].abs()).unwrap();
    let i = (omit + 1) % 3;
    let j = (omit + 2) % 3;
    ordered.sort_by(|a, b| coord_cmp(a, b, i).then_with(|| coord_cmp(a, b, j)));
    fn half<'a>(order: impl Iterator<Item = &'a Point>, i: usize, j: usize) -> Vec<&'a Point> {
        let mut hull = Vec::new();
        for p in order {
            while hull.len() >= 2 && !left_turn(hull[hull.len() - 2], hull[hull.len() - 1], p, i, j)
            {
                hull.pop();
            }
            hull.push(p);
        }
        hull.pop();
        hull
    }
    let mut boundary = half(ordered.iter(), i, j);
    boundary.extend(half(ordered.iter().rev(), i, j));
    boundary.into_iter().cloned().collect()
}

fn append_distinct(polygon: &mut Vec<Point>, p: &Point) {
    if !polygon.contains(p) {
        polygon.push(p.clone());
    }
}

fn cut(faces: &mut Faces, plane: &Plane, spatial: bool) {
    let mut values = HashMap::new();
    for p in faces.iter().flatten() {
        values.entry(p).or_insert_with(|| evaluate(plane, p));
    }
    if values.values().all(|h| !h.is_positive()) {
        return;
    }
    if values.values().all(|h| h.is_positive()) {
        faces.clear();
        return;
    }
    let mut retained = Vec::new();
    let mut section = BTreeSet::new();
    for face in faces.iter() {
        let mut polygon = Vec::new();
        let mut a = face.last().unwrap();
        for b in face {
            let u = &values[a];
            let v = &values[b];
            if matches!(
                (u.sign(), v.sign()),
                (Sign::Minus, Sign::Plus) | (Sign::Plus, Sign::Minus)
            ) {
                let p = intersection(a, b, u, v);
                append_distinct(&mut polygon, &p);
                if spatial {
                    section.insert(p);
                }
            }
            if !v.is_positive() {
                append_distinct(&mut polygon, b);
                if spatial && v.is_zero() {
                    section.insert(b.clone());
                }
            }
            a = b;
        }
        if !polygon.is_empty() {
            retained.push(polygon);
        }
    }
    if !section.is_empty() {
        retained.push(section_polygon(section, plane));
    }
    *faces = retained;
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
    let mut cell = domain.to_vec();
    for plane in cuts {
        cut(&mut cell, plane, spatial);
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

#[pyfunction]
fn clipped_skeletons(
    py: Python<'_>,
    corners: Vec<Point>,
    cuts: Vec<Vec<Plane>>,
    spatial: bool,
) -> PyResult<Vec<Skeleton>> {
    if corners.is_empty()
        || (spatial && corners.len() != 4)
        || corners.iter().any(|p| !p[3].is_positive())
    {
        return Err(PyValueError::new_err("Expected homogeneous points with positive denominator and four corners for a spatial cell"));
    }
    Ok(py.detach(move || {
        let domain = facets(&corners, spatial);
        cuts.iter()
            .map(|planes| clip_owner(&domain, planes, spatial))
            .collect()
    }))
}

#[pymodule]
fn _dfn_clip(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(clipped_skeletons, m)?)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn point(x: i64, y: i64, z: i64, w: i64) -> Point {
        [x.into(), y.into(), z.into(), w.into()]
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
}
