//! Exact clipping in the intrinsic coordinates of an atomic edge or triangle.

use super::{primitive, Point, Skeleton};
use num_bigint::{BigInt, Sign};
use num_traits::{One, Signed, Zero};
use std::cmp::Ordering;
use std::collections::HashMap;

// The input is an ordered convex ring, or the remaining interval or point.
// Match the undirected, lexicographically ordered edge IDs of the Cartesian clipper.
fn boundary(vertices: Vec<Point>) -> Skeleton {
    let n = vertices.len();
    let mut edges = Vec::with_capacity(n);
    if n >= 2 {
        edges.push((0, 1));
    }
    if n > 2 {
        edges.push((0, n - 1));
        edges.extend((1..n - 1).map(|i| (i, i + 1)));
    }
    (vertices, edges)
}

pub(super) fn interval(corners: &[Point], cuts: impl Iterator<Item = [BigInt; 2]>) -> Skeleton {
    // Keep the two bounds of A + t(B-A). Compare fractions without division.
    let mut lo = (BigInt::zero(), BigInt::one());
    let mut hi = (BigInt::one(), BigInt::one());
    let mut lower_first = true;
    for [a, b] in cuts {
        let lower = a.is_positive();
        let (bound, other) = match (lower, b.is_positive()) {
            (true, true) => return (vec![], vec![]),
            (false, false) => continue,
            (true, false) => (&mut lo, &hi),
            (false, true) => (&mut hi, &lo),
        };
        let num = a.abs();
        let den = &num + b.abs();
        let tighter = if lower {
            Ordering::Greater
        } else {
            Ordering::Less
        };
        if (&num * &bound.1).cmp(&(&bound.0 * &den)) == tighter {
            if (&num * &other.1).cmp(&(&other.0 * &den)) == tighter {
                return (vec![], vec![]);
            }
            *bound = (num, den);
            // A strictly crossing cut emits its new endpoint first in the ring.
            lower_first = lower;
        }
    }
    let point = |(num, den): &(BigInt, BigInt)| {
        let rest = den - num;
        primitive(std::array::from_fn(|i| {
            &rest * &corners[0][i] + num * &corners[1][i]
        }))
    };
    if &lo.0 * &hi.1 == &hi.0 * &lo.1 {
        return boundary(vec![point(&lo)]);
    }
    let ends = if lower_first { [lo, hi] } else { [hi, lo] };
    boundary(ends.iter().map(point).collect())
}

type Weights = [BigInt; 3];

// Atomic corners have unit homogeneous denominator.
pub(super) fn has_area(corners: &[Point]) -> bool {
    let u: Weights = std::array::from_fn(|i| &corners[1][i] - &corners[0][i]);
    let v: Weights = std::array::from_fn(|i| &corners[2][i] - &corners[0][i]);
    [(0, 1), (0, 2), (1, 2)]
        .iter()
        .any(|&(i, j)| &u[i] * &v[j] != &u[j] * &v[i])
}

enum Position {
    Corner(usize),
    Intersection(Weights, Junction),
}

struct Vertex {
    position: Position,
    incoming: usize, // Supporting line of the edge from the previous vertex.
}

#[derive(Clone, Copy)]
enum LineSource {
    Side(usize),
    Owner(usize),
}

struct Line {
    weights: Weights,
    source: LineSource,
}

#[derive(Eq, Hash, PartialEq)]
enum Junction {
    Side { side: usize, owners: [usize; 2] },
    Interior([usize; 3]),
}

impl Junction {
    fn new(owner: usize, incoming: LineSource, cutter: usize) -> Self {
        match incoming {
            LineSource::Side(side) => Self::Side {
                side,
                owners: [owner.min(cutter), owner.max(cutter)],
            },
            LineSource::Owner(other) => {
                let mut owners = [owner, other, cutter];
                owners.sort_unstable();
                Self::Interior(owners)
            }
        }
    }
}

fn unit(i: usize) -> Weights {
    std::array::from_fn(|k| BigInt::from(u32::from(k == i)))
}

fn crossing(edge: &Weights, cut: &Weights) -> Weights {
    // Intersection of two lines in barycentric coordinates. A strict crossing
    // inside the triangle has nonzero weights of one sign. Keep a positive sum.
    let p: Weights = std::array::from_fn(|i| {
        let j = (i + 1) % 3;
        let k = (i + 2) % 3;
        &edge[j] * &cut[k] - &edge[k] * &cut[j]
    });
    if p.iter().any(Signed::is_negative) {
        p.map(|n| -n)
    } else {
        p
    }
}

fn triangle_ring(owner: usize, cuts: impl Iterator<Item = (usize, Weights)>) -> Vec<Vertex> {
    // Each line gives an affine power difference at the original three corners.
    // Every current edge stays on an original side or an earlier cutting line.
    let mut lines: Vec<_> = (0..3)
        .map(|i| Line {
            weights: unit(i),
            source: LineSource::Side(i),
        })
        .collect();
    let mut polygon: Vec<_> = (0..3)
        .map(|i| Vertex {
            position: Position::Corner(i),
            incoming: (i + 1) % 3,
        })
        .collect();
    for (cutter, cut) in cuts {
        let side: Vec<_> = polygon
            .iter()
            .map(|v| match &v.position {
                Position::Corner(i) => cut[*i].sign(),
                Position::Intersection(weights, _) => super::support::dot(&cut, weights).sign(),
            })
            .collect();
        if !side.contains(&Sign::Plus) {
            continue;
        }
        if side.iter().all(|&s| s == Sign::Plus) {
            return Vec::new();
        }
        let new_line = lines.len();
        let last = polygon.len() - 1;
        let mut next = Vec::with_capacity(polygon.len() + 1);
        for (i, mut v) in polygon.into_iter().enumerate() {
            let previous = if i == 0 { side[last] } else { side[i - 1] };
            let enters = previous == Sign::Plus;
            let crossed = matches!(
                (previous, side[i]),
                (Sign::Minus, Sign::Plus) | (Sign::Plus, Sign::Minus)
            );
            // A collapsed segment traverses the same edge in both directions.
            if crossed && (last != 1 || i == 0) {
                let edge = &lines[v.incoming];
                next.push(Vertex {
                    position: Position::Intersection(
                        crossing(&edge.weights, &cut),
                        Junction::new(owner, edge.source, cutter),
                    ),
                    incoming: if enters && last != 1 {
                        new_line
                    } else {
                        v.incoming
                    },
                });
            }
            if side[i] != Sign::Plus {
                if last > 1 && enters && side[i] == Sign::NoSign {
                    v.incoming = new_line;
                }
                next.push(v);
            }
        }
        lines.push(Line {
            weights: cut,
            source: LineSource::Owner(cutter),
        });
        polygon = next;
    }
    polygon
}

pub(super) struct Triangle<'a> {
    corners: &'a [Point],
    projections: HashMap<Junction, Point>,
}

impl<'a> Triangle<'a> {
    pub(super) fn new(corners: &'a [Point]) -> Self {
        Self {
            corners,
            projections: HashMap::new(),
        }
    }

    pub(super) fn clip(
        &mut self,
        owner: usize,
        cuts: impl Iterator<Item = (usize, Weights)>,
    ) -> Skeleton {
        let corners = self.corners;
        boundary(
            triangle_ring(owner, cuts)
                .into_iter()
                .map(|v| match v.position {
                    Position::Corner(i) => corners[i].clone(),
                    Position::Intersection(weights, key) => {
                        // Changing the owner only changes the basis of the same two equalities.
                        // A strict crossing gives their unique intersection. Keep its Cartesian
                        // normalization for the other owners of this triangle.
                        self.projections
                            .entry(key)
                            .or_insert_with(|| {
                                primitive(std::array::from_fn(|i| {
                                    &weights[0] * &corners[0][i]
                                        + &weights[1] * &corners[1][i]
                                        + &weights[2] * &corners[2][i]
                                }))
                            })
                            .clone()
                    }
                })
                .collect(),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{clip_owner, evaluate, facets};

    fn norm2(p: &Point) -> BigInt {
        p[..3].iter().map(|x| x * x).sum()
    }

    #[test]
    fn three_owners_recover_one_shared_interior_vertex_and_three_edge_vertices() {
        let shift = BigInt::one() << 83_u32;
        let corners = [[0, 0, 0, 1], [8, 0, 0, 1], [4, 7, 0, 1]].map(|p| {
            let mut point = p.map(BigInt::from);
            point[0] += &shift;
            point
        });
        let mut triangle = Triangle::new(&corners);
        let mut intersections = std::collections::HashSet::new();
        for (i, a) in corners.iter().enumerate() {
            let planes = corners
                .iter()
                .enumerate()
                .filter(|&(j, _)| j != i)
                .map(|(_, b)| {
                    std::array::from_fn(|k| {
                        if k == 3 {
                            norm2(b) - norm2(a)
                        } else {
                            (&b[k] - &a[k]) << 1
                        }
                    })
                })
                .collect::<Vec<_>>();
            let other = (0..corners.len()).filter(|&j| j != i);
            let cuts = other.zip(
                planes
                    .iter()
                    .map(|p| corners.each_ref().map(|v| evaluate(p, v))),
            );
            let observed = triangle.clip(i, cuts);
            assert_eq!(
                observed,
                clip_owner(&facets(&corners, false), &planes, false)
            );
            intersections.extend(observed.0.into_iter().filter(|v| !corners.contains(v)));
        }
        assert_eq!(intersections.len(), 4);
        assert_eq!(triangle.projections.len(), intersections.len());
    }
}
