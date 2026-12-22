//! Exact atomic support preparation on one immutable integer-lattice frame.

use super::{clip_owner, facets, planar, support, Plane, Point};
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Signed, ToPrimitive};
use pyo3::{exceptions::PyValueError, prelude::*};
use std::cmp::Ordering;

type OwnerGeometry = (Vec<usize>, support::FreeSkeleton);

#[pyclass(frozen)]
pub(super) struct AtomFrame {
    atoms: Vec<Point>, // x, y, z, squared expanded radius
    machine_atoms: Option<Vec<[i128; 4]>>,
    constants: Vec<BigInt>,
    largest_weight: BigInt,
    axes: [Vec<usize>; 3],
    rank: Vec<usize>,
}

fn corner_power(a: &Point, site: &Point) -> BigInt {
    let delta: [BigInt; 3] = std::array::from_fn(|i| &a[i] - &site[i]);
    support::dot(&delta, &delta) - &site[3]
}

fn checked_power(a: &[i128; 4], site: &[i128; 4]) -> Option<i128> {
    let distance = (0..3).try_fold(0_i128, |sum, i| {
        let delta = a[i].checked_sub(site[i])?;
        sum.checked_add(delta.checked_mul(delta)?)
    })?;
    distance.checked_sub(site[3])
}

fn checked_powers(atoms: &[[i128; 4]], ids: &[usize], site: usize) -> Option<[i128; 4]> {
    let mut powers = [0; 4];
    for (&corner, power) in ids.iter().zip(&mut powers) {
        *power = checked_power(&atoms[corner], &atoms[site])?;
    }
    Some(powers)
}

#[pymethods]
impl AtomFrame {
    #[new]
    fn new(atoms: Vec<Point>, sites: Vec<usize>) -> PyResult<Self> {
        if sites.is_empty()
            || sites.iter().any(|&i| i >= atoms.len())
            || atoms.iter().any(|a| a[3].is_negative())
        {
            return Err(PyValueError::new_err(
                "Expected valid site indices and nonnegative squared radii",
            ));
        }
        let mut rank = vec![usize::MAX; atoms.len()];
        for (k, &id) in sites.iter().enumerate() {
            if rank[id] != usize::MAX {
                return Err(PyValueError::new_err("Duplicate power site"));
            }
            rank[id] = k;
        }
        let largest_weight = sites.iter().map(|&i| &atoms[i][3]).max().unwrap().clone();
        let axes = std::array::from_fn(|d| {
            let mut ids = sites.clone();
            ids.sort_unstable_by(|&a, &b| atoms[a][d].cmp(&atoms[b][d]).then_with(|| a.cmp(&b)));
            ids
        });
        let constants = atoms
            .iter()
            .map(|a| &a[0] * &a[0] + &a[1] * &a[1] + &a[2] * &a[2] - &a[3])
            .collect();
        let machine_atoms = atoms
            .iter()
            .map(|a| {
                Some([
                    a[0].to_i128()?,
                    a[1].to_i128()?,
                    a[2].to_i128()?,
                    a[3].to_i128()?,
                ])
            })
            .collect();
        Ok(Self {
            atoms,
            machine_atoms,
            constants,
            largest_weight,
            axes,
            rank,
        })
    }

    fn build(&self, py: Python<'_>, supports: Vec<Vec<usize>>) -> PyResult<Vec<AtomicSupport>> {
        if supports
            .iter()
            .any(|ids| !(2..=4).contains(&ids.len()) || ids.iter().any(|&i| i >= self.atoms.len()))
        {
            return Err(PyValueError::new_err(
                "Expected two to four in-range atomic corners per support",
            ));
        }
        Ok(py.detach(|| supports.iter().map(|ids| self.build_one(ids)).collect()))
    }

    fn lower_power_sites(
        &self,
        py: Python<'_>,
        point: Point,
        vertex: usize,
    ) -> PyResult<Vec<usize>> {
        py.detach(|| self.lower_sites(&point, vertex))
    }
}

struct Candidate<T> {
    id: usize,
    powers: Vec<T>,
    total: T,
}

impl AtomFrame {
    fn box_sites<'a>(
        &'a self,
        bounds: &'a [(BigInt, BigInt); 3],
    ) -> impl Iterator<Item = usize> + 'a {
        let mut span = &self.axes[0][..];
        for (d, (lo, hi)) in bounds.iter().enumerate() {
            if lo > hi {
                span = &[];
                break;
            }
            let axis = &self.axes[d];
            let start = axis.partition_point(|&i| &self.atoms[i][d] < lo);
            let end = axis.partition_point(|&i| &self.atoms[i][d] <= hi);
            if end - start < span.len() {
                span = &axis[start..end];
            }
        }
        span.iter().copied().filter(move |&i| {
            bounds
                .iter()
                .enumerate()
                .all(|(d, (lo, hi))| lo <= &self.atoms[i][d] && &self.atoms[i][d] <= hi)
        })
    }

    fn lower_sites(&self, q: &Point, vertex: usize) -> PyResult<Vec<usize>> {
        let den = &q[3];
        if !den.is_positive() || vertex >= self.atoms.len() {
            return Err(PyValueError::new_err(
                "Expected a positive denominator and an in-range comparison atom",
            ));
        }
        // A strictly lower-power site lies inside this sphere about q.
        // Distances are in integer numerator units. The ceiling and floor
        // select every lattice coordinate in the closed bounding box.
        let radius2 =
            support::power_numerator(q, &self.atoms[vertex]) + den * den * &self.largest_weight;
        if !radius2.is_positive() {
            return Ok(Vec::new());
        }
        let radius = radius2.sqrt();
        let bounds = std::array::from_fn(|d| {
            (
                (&q[d] - &radius).div_ceil(den),
                (&q[d] + &radius).div_floor(den),
            )
        });
        let twice: [BigInt; 3] = std::array::from_fn(|d| &q[d] << 1);
        let score = |i: usize| {
            (&twice[0] * &self.atoms[i][0]
                + &twice[1] * &self.atoms[i][1]
                + &twice[2] * &self.atoms[i][2])
                - den * &self.constants[i]
        };
        let threshold = score(vertex);
        let mut hits: Vec<_> = self
            .box_sites(&bounds)
            .filter(|&i| score(i) > threshold)
            .collect();
        hits.sort_unstable_by_key(|&i| self.rank[i]);
        Ok(hits)
    }

    fn owners(&self, ids: &[usize], upper: &BigInt) -> Vec<Candidate<BigInt>> {
        // If power at a corner is <= upper, every coordinate differs by
        // at most floor(sqrt(upper + largest_weight)) on this integer lattice.
        let radius2 = upper + &self.largest_weight;
        if radius2.is_negative() {
            return Vec::new();
        }
        let radius = radius2.sqrt();
        let bounds = std::array::from_fn(|d| {
            (
                ids.iter().map(|&i| &self.atoms[i][d]).min().unwrap() - &radius,
                ids.iter().map(|&i| &self.atoms[i][d]).max().unwrap() + &radius,
            )
        });
        if let Some(owners) = self.machine_owners(ids, upper, &bounds) {
            return owners;
        }
        let candidates = self
            .box_sites(&bounds)
            .filter_map(|i| {
                let powers: Vec<_> = ids
                    .iter()
                    .map(|&v| corner_power(&self.atoms[v], &self.atoms[i]))
                    .collect();
                powers.iter().any(|p| p <= upper).then(|| Candidate {
                    id: i,
                    total: powers.iter().sum(),
                    powers,
                })
            })
            .collect();
        self.undominated(candidates)
    }

    fn machine_owners(
        &self,
        ids: &[usize],
        upper: &BigInt,
        bounds: &[(BigInt, BigInt); 3],
    ) -> Option<Vec<Candidate<BigInt>>> {
        let atoms = self.machine_atoms.as_deref()?;
        let limit = upper.to_i128()?;
        let mut candidates = Vec::new();
        for i in self.box_sites(bounds) {
            let Some(powers) = checked_powers(atoms, ids, i) else {
                // An overflowing candidate can still be rejected by the exact
                // cutoff. Use the wide owner search if it must participate.
                if ids
                    .iter()
                    .all(|&v| corner_power(&self.atoms[v], &self.atoms[i]) > *upper)
                {
                    continue;
                }
                return None;
            };
            let powers = &powers[..ids.len()];
            if powers.iter().any(|&p| p <= limit) {
                let total = powers
                    .iter()
                    .try_fold(0_i128, |sum, &p| sum.checked_add(p))?;
                candidates.push(Candidate {
                    id: i,
                    powers: powers.to_vec(),
                    total,
                });
            }
        }
        // Only the retained owners need arbitrary-precision values for clipping.
        Some(
            self.undominated(candidates)
                .into_iter()
                .map(|c| Candidate {
                    id: c.id,
                    powers: c.powers.into_iter().map(BigInt::from).collect(),
                    total: BigInt::from(c.total),
                })
                .collect(),
        )
    }

    fn undominated<T: Ord>(&self, mut candidates: Vec<Candidate<T>>) -> Vec<Candidate<T>> {
        candidates.sort_unstable_by(|a, b| {
            a.total
                .cmp(&b.total)
                .then_with(|| self.rank[a.id].cmp(&self.rank[b.id]))
        });
        let mut owners: Vec<Candidate<T>> = Vec::new();
        for c in candidates {
            if !owners
                .iter()
                .any(|b| b.powers.iter().zip(&c.powers).all(|(x, y)| x < y))
            {
                owners.push(c);
            }
        }
        owners
    }

    fn build_one(&self, ids: &[usize]) -> AtomicSupport {
        let upper = ids
            .iter()
            .map(|&i| {
                ids.iter()
                    .map(|&v| corner_power(&self.atoms[v], &self.atoms[i]))
                    .max()
                    .unwrap()
            })
            .min()
            .unwrap();
        let owners = self.owners(ids, &upper);
        // A strict dominator of a covering ball also covers every corner.
        if owners
            .iter()
            .any(|c| c.powers.iter().all(|v| !v.is_positive()))
        {
            return AtomicSupport::empty();
        }
        let corners: Vec<_> = ids
            .iter()
            .map(|&i| {
                let mut p = self.atoms[i].clone();
                p[3] = BigInt::one();
                p
            })
            .collect();
        let ids: Vec<_> = owners.iter().map(|a| a.id).collect();
        let sites: Vec<_> = ids.iter().map(|&i| self.atoms[i].clone()).collect();
        let spatial = corners.len() == 4;
        let mut triangle = (corners.len() == 3 && planar::has_area(&corners))
            .then(|| planar::Triangle::new(&corners));
        let interval = corners.len() == 2 && corners[0] != corners[1];
        let domain = facets(&corners, spatial);
        let skeleton = support::assemble(&sites, |owner| {
            let a = &owners[owner];
            let cutters = owners
                .iter()
                .enumerate()
                .filter(|(_, b)| a.powers.iter().zip(&b.powers).any(|(x, y)| x > y));
            if let Some(triangle) = triangle.as_mut() {
                return triangle.clip(
                    owner,
                    cutters.map(|(j, b)| (j, std::array::from_fn(|k| &a.powers[k] - &b.powers[k]))),
                );
            }
            if interval {
                return planar::interval(
                    &corners,
                    cutters.map(|(_, b)| std::array::from_fn(|k| &a.powers[k] - &b.powers[k])),
                );
            }
            let cuts: Vec<Plane> = cutters
                .map(|(_, b)| {
                    let (i, j) = (a.id, b.id);
                    std::array::from_fn(|d| {
                        if d == 3 {
                            &self.constants[j] - &self.constants[i]
                        } else {
                            (&self.atoms[j][d] - &self.atoms[i][d]) << 1
                        }
                    })
                })
                .collect();
            clip_owner(&domain, &cuts, spatial)
        });
        let mut representatives = vec![None; skeleton.0.len()];
        for &(id, witness) in &skeleton.2 {
            representatives[id] = Some(witness);
        }
        AtomicSupport {
            ids,
            sites,
            skeleton,
            representatives,
        }
    }
}

#[pyclass(frozen)]
pub(super) struct AtomicSupport {
    ids: Vec<usize>,
    sites: Vec<Point>,
    skeleton: support::FreeSkeleton,
    representatives: Vec<Option<usize>>,
}

impl AtomicSupport {
    fn empty() -> Self {
        Self {
            ids: Vec::new(),
            sites: Vec::new(),
            skeleton: (Vec::new(), Vec::new(), Vec::new()),
            representatives: Vec::new(),
        }
    }
}

#[pymethods]
impl AtomicSupport {
    fn witnesses(&self) -> Vec<Point> {
        self.skeleton
            .2
            .iter()
            .filter(|(i, w)| i == w)
            .map(|&(i, _)| self.skeleton.0[i].clone())
            .collect()
    }

    fn geometry(&self) -> OwnerGeometry {
        (self.ids.clone(), self.skeleton.clone())
    }

    fn locate(&self, point: Point) -> PyResult<Point> {
        if !point[3].is_positive() {
            return Err(PyValueError::new_err(
                "Expected a positive homogeneous denominator",
            ));
        }
        let (vertices, cells, _) = &self.skeleton;
        // Compare powers with a common positive denominator at the query point.
        let nearest = self
            .sites
            .iter()
            .enumerate()
            .filter(|(i, _)| !cells[*i].is_empty())
            .map(|(i, site)| (support::power_numerator(&point, site), self.ids[i], i))
            .min();
        let Some((power, _, i)) = nearest else {
            return Err(PyValueError::new_err(
                "Point location requires a strictly free point on the support",
            ));
        };
        if !power.is_positive() {
            return Err(PyValueError::new_err(
                "Point location requires a strictly free point on the support",
            ));
        }
        let radial = support::radial(&point, &self.sites[i]);
        let projection = |p: &Point| &radial[0] * &p[0] + &radial[1] * &p[1] + &radial[2] * &p[2];
        let mut cell = cells[i].iter().copied();
        let mut best = cell.next().unwrap();
        let mut value = projection(&vertices[best]);
        // The cell is sorted in Cartesian lexicographic order. Keep the first tie.
        for j in cell {
            let other = projection(&vertices[j]);
            if (&other * &vertices[best][3]).cmp(&(&value * &vertices[j][3])) == Ordering::Greater {
                best = j;
                value = other;
            }
        }
        let witness = self.representatives[best].ok_or_else(|| {
            PyValueError::new_err("The point has no free projection on this support")
        })?;
        Ok(vertices[witness].clone())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(x: i64, y: i64, z: i64, w: i64) -> Point {
        [x, y, z, w].map(BigInt::from)
    }

    #[test]
    fn machine_width_powers_match_bigint_at_contacts_and_on_overflow() {
        let far = (1_i128 << 63) - 1;
        let atoms = [[0, 0, 0, 4], [2, 0, 0, 1], [far, far, far, far * far]];
        assert_eq!(checked_power(&atoms[1], &atoms[0]), Some(0));
        assert_eq!(checked_power(&atoms[0], &atoms[1]), Some(3));
        assert_eq!(checked_power(&atoms[0], &atoms[2]), None);

        let lattice: Vec<_> = atoms.map(|a| a.map(BigInt::from)).into();
        let machine = AtomFrame::new(lattice.clone(), vec![0, 1, 2]).unwrap();
        let mut exact = AtomFrame::new(lattice, vec![0, 1, 2]).unwrap();
        exact.machine_atoms = None;
        for ids in [[0, 1], [0, 2], [1, 2]] {
            assert_eq!(
                machine.build_one(&ids).geometry(),
                exact.build_one(&ids).geometry(),
            );
        }
    }

    #[test]
    fn planar_supports_match_cartesian_clipping_through_dimension_changes() {
        use crate::{clip_owner, evaluate, facets, planar};
        let shift = BigInt::one() << 83_u32;
        let mut corners = [p(0, 0, 0, 1), p(8, 1, 0, 1), p(0, 7, 2, 1)];
        let tiny = BigInt::one() << 129_u32;
        for a in &mut corners {
            a[0] += &shift;
        }
        let planes = [
            p(1, 0, 0, 5),
            p(-1, 0, 0, -1),
            p(0, 1, 0, 4),
            p(0, -1, 0, -1),
            p(2, 0, 0, 10),
            p(0, -1, 0, -4),
            [tiny.clone(), 0.into(), 0.into(), &tiny * 2 - 1],
            p(0, 1, 0, 1),
        ]
        .map(|mut plane| {
            plane[3] += &plane[0] * &shift;
            plane
        });
        for order in [[0, 1, 2], [2, 1, 0], [1, 2, 0]] {
            let c = order.map(|i| corners[i].clone());
            assert!(planar::has_area(&c));
            for end in 0..=planes.len() {
                let planes = &planes[..end];
                let heights = planes
                    .iter()
                    .map(|plane| std::array::from_fn(|i| evaluate(plane, &c[i])));
                assert_eq!(
                    planar::Triangle::new(&c).clip(0, (1..).zip(heights)),
                    clip_owner(&facets(&c, false), planes, false)
                );
                let heights = planes
                    .iter()
                    .map(|plane| std::array::from_fn(|i| evaluate(plane, &c[i])));
                assert_eq!(
                    planar::interval(&c[..2], heights),
                    clip_owner(&facets(&c[..2], false), planes, false)
                );
            }
        }
        assert!(!planar::has_area(&[
            p(0, 0, 0, 1),
            p(2, 3, 4, 1),
            p(4, 6, 8, 1)
        ]));
        assert!(!planar::has_area(&[
            p(0, 0, 0, 1),
            p(0, 0, 0, 1),
            p(1, 0, 0, 1)
        ]));
    }

    #[test]
    fn atomic_interval_has_one_witness_and_rejects_strict_contact() {
        let frame = AtomFrame::new(vec![p(0, 0, 0, 1), p(6, 0, 0, 1)], vec![0, 1]).unwrap();
        let support = frame.build_one(&[0, 1]);
        assert_eq!(support.witnesses(), vec![p(3, 0, 0, 1)]);
        assert_eq!(support.locate(p(4, 0, 0, 1)).unwrap(), p(3, 0, 0, 1));
        assert!(support.locate(p(1, 0, 0, 1)).is_err());
        assert!(support.locate(p(5, 0, 0, 1)).is_err());
    }

    #[test]
    fn an_external_ball_and_a_coincident_stronger_site_survive_pruning() {
        let frame = AtomFrame::new(
            vec![p(0, 0, 0, 1), p(6, 0, 0, 1), p(3, 0, 0, 1), p(3, 0, 0, 9)],
            vec![0, 1, 3],
        )
        .unwrap();
        assert!(frame.build_one(&[0, 1]).witnesses().is_empty());
    }

    #[test]
    fn successive_planar_cuts_match_ordered_vertices_on_oblique_domains() {
        use crate::{clip_owner, evaluate, facets, planar};
        let c = [p(-3, 2, 1, 1), p(8, 1, 0, 1), p(0, 7, 2, 1)];
        let domain = facets(&c, false);
        let mut state = 31_u32;
        let mut draw = || {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            i64::from(state >> 16) % 15 - 7
        };
        for _ in 0..160 {
            let mut cuts = Vec::new();
            for _ in 0..6 {
                cuts.push(p(draw(), draw(), draw(), 3 * draw()));
                let lines = cuts
                    .iter()
                    .map(|plane| std::array::from_fn(|i| evaluate(plane, &c[i])));
                assert_eq!(
                    planar::Triangle::new(&c).clip(0, (1..).zip(lines)),
                    clip_owner(&domain, &cuts, false)
                );
                let lines = cuts
                    .iter()
                    .map(|plane| std::array::from_fn(|i| evaluate(plane, &c[i])));
                assert_eq!(
                    planar::interval(&c[..2], lines),
                    clip_owner(&facets(&c[..2], false), &cuts, false)
                );
            }
        }
    }

    #[test]
    fn location_requires_a_positive_denominator_and_nonempty_frame_sites() {
        assert!(AtomFrame::new(vec![p(0, 0, 0, 1)], vec![]).is_err());
        assert!(AtomFrame::new(vec![p(0, 0, 0, 1)], vec![3]).is_err());
        assert!(AtomFrame::new(vec![p(0, 0, 0, 1)], vec![0, 0]).is_err());
        let frame = AtomFrame::new(vec![p(0, 0, 0, 1), p(6, 0, 0, 1)], vec![0, 1]).unwrap();
        let interval = frame.build_one(&[0, 1]);
        assert!(interval.locate(p(3, 0, 0, 0)).is_err());
        assert!(interval.locate(p(-3, 0, 0, -1)).is_err());
    }

    #[test]
    fn bounded_lower_power_search_matches_a_full_scan_in_original_site_order() {
        let shift = -(BigInt::one() << 81_u32);
        let mut atoms = vec![
            p(0, 0, 0, 4),
            p(2, 0, 0, 4),
            p(-3, 4, 0, 2),
            p(0, 0, 0, 9),
            p(-5, -3, 1, 50),
            p(43, 28, 0, 16),
        ];
        for atom in &mut atoms {
            atom[0] += &shift;
        }
        let sites = [4, 3, 1, 5, 2];
        let frame = AtomFrame::new(atoms, sites.to_vec()).unwrap();
        let den = BigInt::one() << 101_u32;
        for x in [-17, -1, 0, 1, 3, 21] {
            for step in [-1, 0, 1] {
                let q = [
                    (&shift + x) * &den + step,
                    (-5).into(),
                    7.into(),
                    den.clone(),
                ];
                for vertex in 0..frame.atoms.len() {
                    let reference = support::power_numerator(&q, &frame.atoms[vertex]);
                    let expected: Vec<_> = sites
                        .iter()
                        .copied()
                        .filter(|&i| support::power_numerator(&q, &frame.atoms[i]) < reference)
                        .collect();
                    assert_eq!(frame.lower_sites(&q, vertex).unwrap(), expected);
                }
            }
        }
        assert!(frame.lower_sites(&p(0, 0, 0, 0), 0).is_err());
        assert!(frame.lower_sites(&p(0, 0, 0, -1), 0).is_err());
        assert!(frame
            .lower_sites(&p(0, 0, 0, 1), frame.atoms.len())
            .is_err());
    }
}
