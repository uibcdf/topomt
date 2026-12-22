//! Strict components of a clipped power skeleton in homogeneous coordinates.

use super::{clip_owner, coord_cmp, facets, Plane, Point};
use num_bigint::BigInt;
use num_traits::Signed;
use std::collections::HashMap;

pub(super) type FreeSkeleton = (Vec<Point>, Vec<Vec<usize>>, Vec<(usize, usize)>);

pub(super) fn radial(p: &Point, site: &Point) -> [BigInt; 3] {
    std::array::from_fn(|i| &p[i] - &p[3] * &site[i])
}

pub(super) fn dot(a: &[BigInt; 3], b: &[BigInt; 3]) -> BigInt {
    &a[0] * &b[0] + &a[1] * &b[1] + &a[2] * &b[2]
}

pub(super) fn power_numerator(p: &Point, site: &Point) -> BigInt {
    let u = radial(p, site);
    dot(&u, &u) - &site[3] * &p[3] * &p[3]
}

fn clear_between_free_ends(a: &Point, b: &Point, site: &Point, a_power: &BigInt) -> bool {
    let direction = std::array::from_fn(|i| &b[i] * &a[3] - &a[i] * &b[3]);
    let toward = -dot(&radial(a, site), &direction);
    if !toward.is_positive() {
        return true;
    }
    let length2 = dot(&direction, &direction);
    // The projection parameter is toward * b.W / length2. Both ends are free.
    &toward * &b[3] >= length2 || a_power * length2 > &toward * &toward
}

fn root(parents: &mut [usize], mut v: usize) -> usize {
    while parents[v] != v {
        parents[v] = parents[parents[v]];
        v = parents[v];
    }
    v
}

pub(super) fn free_skeleton(
    corners: &[Point],
    cuts: &[Vec<Plane>],
    sites: &[Point],
    spatial: bool,
) -> FreeSkeleton {
    let domain = facets(corners, spatial);
    assemble(sites, |i| clip_owner(&domain, &cuts[i], spatial))
}

pub(super) fn assemble(
    sites: &[Point],
    mut clip: impl FnMut(usize) -> super::Skeleton,
) -> FreeSkeleton {
    let mut known = HashMap::new();
    let mut vertices = Vec::new();
    let mut powers = Vec::new();
    let mut parents = Vec::new();
    let mut cells = Vec::with_capacity(sites.len());
    for (i, site) in sites.iter().enumerate() {
        let (points, edges) = clip(i);
        let ids: Vec<_> = points
            .into_iter()
            .map(|p| {
                *known.entry(p.clone()).or_insert_with(|| {
                    let id = vertices.len();
                    // At a shared vertex every owning power cell has the same power.
                    powers.push(power_numerator(&p, site));
                    vertices.push(p);
                    parents.push(id);
                    id
                })
            })
            .collect();
        for (i, j) in edges {
            let (a, b) = (ids[i], ids[j]);
            if !powers[a].is_positive() || !powers[b].is_positive() {
                continue;
            }
            let (ra, rb) = (root(&mut parents, a), root(&mut parents, b));
            if ra != rb && clear_between_free_ends(&vertices[a], &vertices[b], site, &powers[a]) {
                parents[ra] = rb;
            }
        }
        cells.push(ids);
    }

    // Python's point location breaks ties in Cartesian lexicographic order.
    // Preserve it for each owner and for the canonical component witnesses.
    let mut order: Vec<_> = (0..vertices.len()).collect();
    order.sort_unstable_by(|&i, &j| {
        let (a, b) = (&vertices[i], &vertices[j]);
        coord_cmp(a, b, 0)
            .then_with(|| coord_cmp(a, b, 1))
            .then_with(|| coord_cmp(a, b, 2))
    });
    let mut ranks = vec![0; order.len()];
    let mut first = vec![None; order.len()];
    let mut labels = Vec::new();
    for (rank, id) in order.into_iter().enumerate() {
        ranks[id] = rank;
        if powers[id].is_positive() {
            let witness = *first[root(&mut parents, id)].get_or_insert(id);
            labels.push((id, witness));
        }
    }
    for cell in &mut cells {
        cell.sort_unstable_by_key(|&i| ranks[i]);
    }
    (vertices, cells, labels)
}
