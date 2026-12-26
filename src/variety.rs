//! Affine and projective varieties: dimension, singular points, vanishing ideals.

use crate::groebner::try_groebner_basis;
use crate::ideal::Ideal;
use crate::monomial_order::MonomialOrder;
use crate::polynomial::{Polynomial, PolynomialRing};
use nalgebra::DMatrix;
use serde::{Deserialize, Serialize};

/// An affine variety V(I) for an ideal I.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AffineVariety {
    /// The defining polynomials.
    pub equations: Vec<Polynomial>,
    /// The ambient polynomial ring.
    pub ring: PolynomialRing,
}

impl AffineVariety {
    /// Create a new affine variety from defining equations.
    pub fn new(equations: Vec<Polynomial>, ring: PolynomialRing) -> Self {
        Self { equations, ring }
    }

    /// The empty variety.
    pub fn empty(ring: PolynomialRing) -> Self {
        Self {
            equations: vec![ring.constant(1.0)],
            ring,
        }
    }

    /// Check if a point lies on this variety.
    pub fn contains_point(&self, point: &[f64], tol: f64) -> bool {
        self.equations.iter().all(|f| f.vanishes_at(point, tol))
    }

    /// Dimension over the complex numbers, from the leading monomials of a
    /// Groebner basis. None for the empty variety, and also when it cannot be
    /// computed (more than 20 variables, or the basis is too large).
    pub fn dimension(&self) -> Option<usize> {
        dimension_of(&self.equations, self.ring.num_vars)
    }

    /// Jacobian matrix of the equations at `point`.
    pub fn jacobian_at(&self, point: &[f64]) -> Vec<Vec<f64>> {
        let n = self.ring.num_vars;
        self.equations
            .iter()
            .map(|f| (0..n).map(|i| derivative(f, i).evaluate(point)).collect())
            .collect()
    }

    /// Jacobian criterion: the rank is below the codimension. Meaningful when
    /// the equations generate a radical ideal of one dimension throughout.
    pub fn is_singular_point(&self, point: &[f64], tol: f64) -> bool {
        let n = self.ring.num_vars;
        if point.len() != n || !self.contains_point(point, tol * 10.0) {
            return false;
        }
        let Some(dim) = self.dimension() else {
            return false;
        };
        let jac = self.jacobian_at(point);
        if jac.is_empty() || n == 0 || jac.iter().flatten().any(|v| !v.is_finite()) {
            return false;
        }
        let matrix = DMatrix::from_fn(jac.len(), n, |i, j| jac[i][j]);
        matrix.rank(tol.max(0.0)) < n - dim
    }

    /// Union of two varieties: V(I) ∪ V(J) = V(I·J).
    pub fn union(&self, other: &AffineVariety) -> AffineVariety {
        let mut eqs = Vec::new();
        for a in &self.equations {
            for b in &other.equations {
                eqs.push(a.mul(b));
            }
        }
        AffineVariety::new(eqs, self.ring.clone())
    }

    /// Intersection of two varieties: V(I) ∩ V(J) = V(I+J).
    pub fn intersection(&self, other: &AffineVariety) -> AffineVariety {
        let mut eqs = self.equations.clone();
        eqs.extend(other.equations.iter().cloned());
        AffineVariety::new(eqs, self.ring.clone())
    }

    /// Containment over the complex numbers: every equation of `other` is in
    /// the radical of this ideal. False also when it cannot be computed.
    pub fn is_contained_in(&self, other: &AffineVariety) -> bool {
        let n = self.ring.num_vars;
        if other.ring.num_vars != n || n >= 64 {
            return false;
        }
        // Rabinowitsch: f is in the radical of I iff 1 is in I + (1 - t f).
        let order = MonomialOrder::GrRevLex;
        let lift = |g: &Polynomial| {
            let mut ext = g.clone();
            ext.num_vars = n + 1;
            ext.order = order;
            for term in &mut ext.terms {
                term.exponents.push(0);
            }
            ext
        };
        let t = Polynomial::variable(n, n + 1, order);
        let one = Polynomial::constant(1.0, n + 1, order);
        other.equations.iter().all(|f| {
            let mut gens: Vec<Polynomial> = self.equations.iter().map(lift).collect();
            gens.push(one.sub(&t.mul(&lift(f))));
            try_groebner_basis(&gens, order)
                .is_ok_and(|gb| gb.iter().any(|p| !p.is_zero() && p.total_degree() == 0))
        })
    }

    /// Number of defining equations.
    pub fn num_equations(&self) -> usize {
        self.equations.len()
    }
}

/// A projective variety.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProjectiveVariety {
    /// Homogeneous defining polynomials.
    pub equations: Vec<Polynomial>,
    /// The polynomial ring (with homogenizing variable).
    pub ring: PolynomialRing,
}

impl ProjectiveVariety {
    /// Create a projective variety from homogeneous equations.
    pub fn new(equations: Vec<Polynomial>, ring: PolynomialRing) -> Self {
        Self { equations, ring }
    }

    /// Homogenise each equation. This is the projective closure only when the
    /// equations are already a Groebner basis for a graded order.
    pub fn from_affine(affine_eqs: &[Polynomial], ring: &PolynomialRing) -> Self {
        let hom_ring = PolynomialRing::new(ring.num_vars + 1, ring.order);
        let equations: Vec<Polynomial> = affine_eqs.iter().map(|f| f.homogenize()).collect();
        Self {
            equations,
            ring: hom_ring,
        }
    }

    /// Check if a point in projective coordinates lies on this variety.
    pub fn contains_projective_point(&self, point: &[f64], tol: f64) -> bool {
        // The zero vector is not a projective point.
        point.len() == self.ring.num_vars
            && point.iter().any(|&x| x != 0.0)
            && self.equations.iter().all(|f| f.evaluate(point).abs() < tol)
    }

    /// Dimension over the complex numbers: that of the affine cone minus one.
    /// None if empty, not homogeneous, or not computed.
    pub fn dimension(&self) -> Option<usize> {
        if !self.is_well_defined() {
            return None;
        }
        dimension_of(&self.equations, self.ring.num_vars)?.checked_sub(1)
    }

    /// Check if equations are homogeneous.
    pub fn is_well_defined(&self) -> bool {
        self.equations.iter().all(|f| f.is_homogeneous())
    }

    /// Degree of the projective variety (simplified: product of degrees of defining equations).
    pub fn degree(&self) -> u32 {
        self.equations
            .iter()
            .map(|f| f.total_degree())
            .fold(1u32, u32::saturating_mul)
    }
}

fn derivative(f: &Polynomial, var: usize) -> Polynomial {
    let mut d = f.clone();
    d.terms
        .retain(|t| t.exponents.get(var).is_some_and(|&e| e > 0));
    for t in &mut d.terms {
        t.coeff *= f64::from(t.exponents[var]);
        t.exponents[var] -= 1;
    }
    d
}

fn dimension_of(equations: &[Polynomial], n: usize) -> Option<usize> {
    if n > 20 {
        return None;
    }
    let gb = try_groebner_basis(equations, MonomialOrder::GrRevLex).ok()?;
    let supports: Vec<u32> = gb
        .iter()
        .filter_map(|p| p.leading_monomial())
        .map(|m| {
            (0..m.len())
                .filter(|&i| m[i] > 0)
                .fold(0, |s, i| s | 1 << i)
        })
        .collect();
    // The largest set of variables that holds no leading monomial.
    (0u32..1 << n)
        .filter(|set| supports.iter().all(|&m| m & !set != 0))
        .map(|set| set.count_ones() as usize)
        .max()
}

/// The ideal of all polynomials vanishing on up to 16 points: the intersection
/// of the ideals `(x - p)`. A NaN generator if it cannot be computed or does
/// not pass the check in floating point, which is common beyond a few points.
pub fn vanishing_ideal(points: &[Vec<f64>], ring: &PolynomialRing) -> Ideal {
    let n = ring.num_vars;
    let failed = || Ideal {
        generators: vec![ring.constant(f64::NAN)],
        ring: ring.clone(),
    };
    if points.len() > 16 || n > 8 || points.iter().any(|p| p.len() != n) {
        return failed();
    }
    let mut ideal = Ideal::new(vec![ring.constant(1.0)], ring.clone());
    for point in points {
        let gens = (0..n)
            .map(|i| ring.variable(i).sub(&ring.constant(point[i])))
            .collect();
        ideal = ideal.intersection(&Ideal::new(gens, ring.clone()));
    }
    // Floating point can lose the answer. Give it only if it checks out.
    if is_vanishing_ideal(&ideal, points) {
        ideal
    } else {
        failed()
    }
}

/// Every generator is zero at every point, and the quotient ring has exactly one
/// dimension per distinct point, so nothing is missing either.
fn is_vanishing_ideal(ideal: &Ideal, points: &[Vec<f64>]) -> bool {
    let vanishes = |f: &Polynomial, point: &[f64]| {
        let size: f64 = f
            .terms
            .iter()
            .map(|t| {
                let powers = t.exponents.iter().zip(point);
                powers
                    .fold(t.coeff, |v, (&e, x)| v * x.powf(f64::from(e)))
                    .abs()
            })
            .sum();
        f.evaluate(point).abs() <= 1e-6 * size.max(1e-6)
    };
    if !ideal
        .generators
        .iter()
        .all(|f| points.iter().all(|p| vanishes(f, p)))
    {
        return false;
    }
    let Ok(gb) = try_groebner_basis(&ideal.generators, MonomialOrder::Lex) else {
        return false;
    };
    let leads: Vec<Vec<u32>> = gb.iter().filter_map(|p| p.leading_monomial()).collect();
    let mut distinct: Vec<&Vec<f64>> = Vec::new();
    for p in points {
        if !distinct.contains(&p) {
            distinct.push(p);
        }
    }
    // Monomials that no leading monomial divides, up to one too many.
    let free = |m: &[u32]| !leads.iter().any(|l| l.iter().zip(m).all(|(a, b)| a <= b));
    let n = ideal.ring.num_vars;
    let mut standard = vec![vec![0u32; n]];
    standard.retain(|m| free(m));
    let mut next = 0;
    while next < standard.len() && standard.len() <= distinct.len() {
        for i in 0..n {
            let mut m = standard[next].clone();
            m[i] += 1;
            if free(&m) && !standard.contains(&m) {
                standard.push(m);
            }
        }
        next += 1;
    }
    standard.len() == distinct.len()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ring2() -> PolynomialRing {
        PolynomialRing::new(2, MonomialOrder::Lex)
    }

    fn ring3() -> PolynomialRing {
        PolynomialRing::new(3, MonomialOrder::Lex)
    }

    #[test]
    fn test_affine_variety_contains_point() {
        let ring = ring2();
        // V(x^2 - 1)
        let f = ring.from_raw(vec![(1.0, vec![2, 0]), (-1.0, vec![0, 0])]);
        let v = AffineVariety::new(vec![f], ring);
        assert!(v.contains_point(&[1.0, 0.0], 1e-10));
        assert!(v.contains_point(&[-1.0, 5.0], 1e-10));
        assert!(!v.contains_point(&[2.0, 0.0], 1e-10));
    }

    #[test]
    fn test_affine_variety_union() {
        let ring = ring2();
        // V(x) ∪ V(y)
        let f = ring.from_raw(vec![(1.0, vec![1, 0])]);
        let g = ring.from_raw(vec![(1.0, vec![0, 1])]);
        let v1 = AffineVariety::new(vec![f], ring.clone());
        let v2 = AffineVariety::new(vec![g], ring);
        let union = v1.union(&v2);
        // V(x*y): (0, anything) and (anything, 0)
        assert!(union.contains_point(&[0.0, 5.0], 1e-10));
        assert!(union.contains_point(&[3.0, 0.0], 1e-10));
        assert!(!union.contains_point(&[1.0, 1.0], 1e-10));
    }

    #[test]
    fn test_affine_variety_intersection() {
        let ring = ring2();
        let f = ring.from_raw(vec![(1.0, vec![1, 0])]); // V(x)
        let g = ring.from_raw(vec![(1.0, vec![0, 1])]); // V(y)
        let v1 = AffineVariety::new(vec![f], ring.clone());
        let v2 = AffineVariety::new(vec![g], ring);
        let inter = v1.intersection(&v2);
        // V(x,y) = just the origin
        assert!(inter.contains_point(&[0.0, 0.0], 1e-10));
        assert!(!inter.contains_point(&[1.0, 0.0], 1e-10));
    }

    #[test]
    fn test_affine_variety_dimension() {
        let ring = ring3();
        // V(0) = all of A^3, dimension 3
        let v = AffineVariety::new(vec![], ring);
        assert_eq!(v.dimension(), Some(3));
    }

    #[test]
    fn test_projective_from_affine() {
        let ring = ring2();
        let f = ring.from_raw(vec![(1.0, vec![2, 0]), (-1.0, vec![0, 0])]); // x^2 - 1
        let pv = ProjectiveVariety::from_affine(&[f], &ring);
        assert_eq!(pv.ring.num_vars, 3);
        assert!(pv.is_well_defined());
    }

    #[test]
    fn test_projective_degree() {
        let ring = ring2();
        let f = ring.from_raw(vec![(1.0, vec![2, 0]), (-1.0, vec![0, 0])]);
        let pv = ProjectiveVariety::from_affine(&[f], &ring);
        assert_eq!(pv.degree(), 2);
    }

    #[test]
    fn test_vanishing_ideal() {
        let ring = ring2();
        // Vanishing ideal of points {(0,0), (1,1)}
        let ideal = vanishing_ideal(&[vec![0.0, 0.0], vec![1.0, 1.0]], &ring);
        // Should have 2 generators (one per variable)
        assert_eq!(ideal.num_generators(), 2);
        // x(x-1) should vanish at both points
        let gen = &ideal.generators[0];
        assert!(gen.evaluate(&[0.0, 0.0]).abs() < 1e-10);
        assert!(gen.evaluate(&[1.0, 1.0]).abs() < 1e-10);
    }

    #[test]
    fn test_jacobian() {
        let ring = ring2();
        let f = ring.from_raw(vec![(1.0, vec![2, 0]), (-1.0, vec![0, 0])]); // x^2 - 1
        let v = AffineVariety::new(vec![f], ring);
        let jac = v.jacobian_at(&[1.0, 0.0]);
        // df/dx = 2x = 2, df/dy = 0
        assert!((jac[0][0] - 2.0).abs() < 1e-6);
        assert!(jac[0][1].abs() < 1e-6);
    }

    #[test]
    fn test_singular_point() {
        let ring = ring2();
        // y^2 = x^3 (cusp at origin)
        let f = ring.from_raw(vec![(1.0, vec![0, 2]), (-1.0, vec![3, 0])]);
        let v = AffineVariety::new(vec![f], ring);
        // Origin should be singular
        assert!(v.is_singular_point(&[0.0, 0.0], 1e-6));
    }
}
