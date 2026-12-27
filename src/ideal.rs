//! Polynomial ideals and ideal membership testing.

use crate::groebner::{reduce_by_set, try_groebner_basis};
use crate::monomial_order::MonomialOrder;
use crate::polynomial::{Polynomial, PolynomialRing};
use serde::{Deserialize, Serialize};

/// A polynomial ideal.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Ideal {
    /// Generators of the ideal.
    pub generators: Vec<Polynomial>,
    /// The polynomial ring this ideal lives in.
    pub ring: PolynomialRing,
}

impl Ideal {
    /// Create a new ideal from generators.
    pub fn new(generators: Vec<Polynomial>, ring: PolynomialRing) -> Self {
        let gens: Vec<Polynomial> = generators.into_iter().filter(|p| !p.is_zero()).collect();
        Self {
            generators: gens,
            ring,
        }
    }

    /// The zero ideal {0}.
    pub fn zero(ring: PolynomialRing) -> Self {
        Self {
            generators: vec![],
            ring,
        }
    }

    /// Check if the ideal is the zero ideal.
    pub fn is_zero(&self) -> bool {
        self.generators.is_empty()
    }

    /// Number of generators.
    pub fn num_generators(&self) -> usize {
        self.generators.len()
    }

    /// Ideal membership. False also when it could not be computed.
    pub fn contains(&self, f: &Polynomial) -> bool {
        match try_groebner_basis(&self.generators, self.ring.order) {
            Ok(gb) => {
                let mut f = f.clone();
                f.order = self.ring.order;
                reduce_by_set(&f, &gb).1.is_zero()
            }
            Err(_) => false,
        }
    }

    /// Sum of two ideals (ring sizes must match; checked only in debug builds): I + J = <generators of I ∪ generators of J>.
    pub fn sum(&self, other: &Ideal) -> Ideal {
        debug_assert_eq!(self.ring.num_vars, other.ring.num_vars);
        let mut gens = self.generators.clone();
        gens.extend(other.generators.iter().cloned());
        Ideal::new(gens, self.ring.clone())
    }

    /// Product of two ideals: I * J.
    pub fn product(&self, other: &Ideal) -> Ideal {
        debug_assert_eq!(self.ring.num_vars, other.ring.num_vars);
        let mut gens = Vec::new();
        for a in &self.generators {
            for b in &other.generators {
                gens.push(a.mul(b));
            }
        }
        Ideal::new(gens, self.ring.clone())
    }

    /// `I ∩ J`, by eliminating `t` from `t I + (1 - t) J`. If it cannot be
    /// computed, the single generator is a NaN constant.
    pub fn intersection(&self, other: &Ideal) -> Ideal {
        let n = self.ring.num_vars;
        let order = MonomialOrder::Lex;
        let failed = || Ideal {
            generators: vec![self.ring.constant(f64::NAN)],
            ring: self.ring.clone(),
        };
        if other.ring.num_vars != n || n >= 64 {
            return failed();
        }
        // t comes first, so that Lex eliminates it.
        let lift = |g: &Polynomial| {
            let mut ext = g.clone();
            ext.num_vars = n + 1;
            ext.order = order;
            for term in &mut ext.terms {
                term.exponents.insert(0, 0);
            }
            ext
        };
        let t = Polynomial::variable(0, n + 1, order);
        let one_minus_t = Polynomial::constant(1.0, n + 1, order).sub(&t);
        let mut augmented: Vec<Polynomial> =
            self.generators.iter().map(|g| t.mul(&lift(g))).collect();
        augmented.extend(other.generators.iter().map(|g| one_minus_t.mul(&lift(g))));

        let Ok(gb) = try_groebner_basis(&augmented, order) else {
            return failed();
        };
        let result_gens = gb
            .into_iter()
            .filter(|p| p.terms.iter().all(|t| t.exponents[0] == 0))
            .map(|mut p| {
                p.num_vars = n;
                p.order = self.ring.order;
                for term in &mut p.terms {
                    term.exponents.remove(0);
                }
                p
            })
            .collect();
        Ideal::new(result_gens, self.ring.clone())
    }

    /// Check if this ideal contains another ideal (I ⊇ J).
    pub fn contains_ideal(&self, other: &Ideal) -> bool {
        other.generators.iter().all(|g| self.contains(g))
    }

    /// Check if two ideals are equal.
    pub fn equals(&self, other: &Ideal) -> bool {
        self.contains_ideal(other) && other.contains_ideal(self)
    }

    /// Bounded radical test: true if `f^m` is in I for some
    /// `m in 1..=min(max_power, 64)`. False for `max_power == 0`, and false
    /// (not "no") when no tried power is a member or membership was not
    /// computed. For an exact radical test see
    /// [`crate::variety::AffineVariety::is_contained_in`] (Rabinowitsch trick).
    pub fn radical_contains(&self, f: &Polynomial, max_power: u32) -> bool {
        let mut power = f.clone();
        for _ in 0..max_power.min(64) {
            if self.contains(&power) {
                return true;
            }
            power = power.mul(f);
        }
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::monomial_order::MonomialOrder;

    fn ring2() -> PolynomialRing {
        PolynomialRing::new(2, MonomialOrder::Lex)
    }

    #[test]
    fn test_ideal_creation() {
        let ring = ring2();
        let f = ring.from_raw(vec![(1.0, vec![2, 0]), (-1.0, vec![0, 0])]); // x^2 - 1
        let ideal = Ideal::new(vec![f], ring);
        assert_eq!(ideal.num_generators(), 1);
    }

    #[test]
    fn test_zero_ideal() {
        let ring = ring2();
        let ideal = Ideal::zero(ring);
        assert!(ideal.is_zero());
        assert!(ideal.contains(&Polynomial::zero(2, MonomialOrder::Lex)));
    }

    #[test]
    fn test_ideal_membership_simple() {
        let ring = ring2();
        // I = <x>
        let f = ring.from_raw(vec![(1.0, vec![1, 0])]);
        let ideal = Ideal::new(vec![f], ring.clone());
        // x*y should be in <x>
        let g = ring.from_raw(vec![(1.0, vec![1, 1])]);
        assert!(ideal.contains(&g));
        // y should NOT be in <x>
        let h = ring.from_raw(vec![(1.0, vec![0, 1])]);
        assert!(!ideal.contains(&h));
    }

    #[test]
    fn test_ideal_membership_x_squared_minus_1() {
        let ring = ring2();
        // I = <x^2 - 1>
        let f = ring.from_raw(vec![(1.0, vec![2, 0]), (-1.0, vec![0, 0])]);
        let ideal = Ideal::new(vec![f], ring.clone());
        // (x^2 - 1) * x = x^3 - x should be in the ideal
        let g = ring.from_raw(vec![(1.0, vec![3, 0]), (-1.0, vec![1, 0])]);
        assert!(ideal.contains(&g));
    }

    #[test]
    fn test_ideal_sum() {
        let ring = ring2();
        let f = ring.from_raw(vec![(1.0, vec![1, 0])]); // x
        let g = ring.from_raw(vec![(1.0, vec![0, 1])]); // y
        let i1 = Ideal::new(vec![f], ring.clone());
        let i2 = Ideal::new(vec![g], ring);
        let sum = i1.sum(&i2);
        assert_eq!(sum.num_generators(), 2);
    }

    #[test]
    fn test_ideal_product() {
        let ring = ring2();
        let f = ring.from_raw(vec![(1.0, vec![1, 0])]); // x
        let g = ring.from_raw(vec![(1.0, vec![0, 1])]); // y
        let i1 = Ideal::new(vec![f], ring.clone());
        let i2 = Ideal::new(vec![g], ring.clone());
        let prod = i1.product(&i2);
        assert_eq!(prod.num_generators(), 1);
        // product generator should be x*y
        assert!(prod.contains(&ring.from_raw(vec![(1.0, vec![1, 1])])));
    }
}
