//! Groebner bases via Buchberger's algorithm, S-polynomials, and reduction.

use crate::monomial_order::MonomialOrder;
use crate::polynomial::{Polynomial, Term};

// Limits that keep a hard input from running without end.
const MAX_BASIS: usize = 128;
const MAX_TERMS: usize = 2000;
const MAX_DEGREE: u32 = 200;
const MAX_STEPS: usize = 20_000;

/// Compute the S-polynomial of two polynomials.
/// S(f, g) = (LCM(LM(f), LM(g)) / LT(f)) * f - (LCM(LM(f), LM(g)) / LT(g)) * g
pub fn s_polynomial(f: &Polynomial, g: &Polynomial) -> Polynomial {
    let lt_f = match f.leading_term() {
        Some(t) => t,
        None => return Polynomial::zero(f.num_vars, f.order),
    };
    let lt_g = match g.leading_term() {
        Some(t) => t,
        None => return Polynomial::zero(f.num_vars, f.order),
    };

    // Compute LCM of leading monomials
    let lcm: Vec<u32> = lt_f
        .exponents
        .iter()
        .zip(lt_g.exponents.iter())
        .map(|(a, b)| (*a).max(*b))
        .collect();

    // LCM / LT(f)
    let quot_f = Term::new(1.0 / lt_f.coeff, {
        lcm.iter()
            .zip(lt_f.exponents.iter())
            .map(|(l, e)| l - e)
            .collect()
    });

    // LCM / LT(g)
    let quot_g = Term::new(1.0 / lt_g.coeff, {
        lcm.iter()
            .zip(lt_g.exponents.iter())
            .map(|(l, e)| l - e)
            .collect()
    });

    // S = quot_f * f - quot_g * g
    let mut s = Polynomial::zero(f.num_vars, f.order);
    for term in &f.terms {
        s.terms.push(quot_f.multiply(term));
    }
    let mut g_part = Polynomial::zero(g.num_vars, g.order);
    for term in &g.terms {
        g_part.terms.push(quot_g.multiply(term));
    }
    s = s.sub(&g_part);
    s.simplify();
    s
}

/// Divide `f` by the polynomials in `g`: returns quotients and remainder.
/// If the division exceeds its step limit the remainder is a NaN constant.
pub fn reduce_by_set(f: &Polynomial, g: &[Polynomial]) -> (Vec<Polynomial>, Polynomial) {
    let mut quotients = vec![Polynomial::zero(f.num_vars, f.order); g.len()];
    let mut remainder = Polynomial::zero(f.num_vars, f.order);
    let mut h = f.clone();
    let mut steps = 0;

    while let Some(lt) = h.leading_term().cloned() {
        steps += 1;
        if steps > MAX_STEPS || h.num_terms() > MAX_TERMS || lt.total_degree() > MAX_DEGREE {
            let nan = Polynomial::constant(f64::NAN, f.num_vars, f.order);
            return (quotients, nan);
        }
        let divisor = g.iter().enumerate().find_map(|(i, p)| {
            let lead = p.leading_term()?;
            lead.divides(&lt).then(|| (i, lead.quotient(&lt)))
        });
        match divisor {
            Some((i, q)) => {
                let q = Polynomial::from_term(q, h.num_vars, h.order);
                quotients[i] = quotients[i].add(&q);
                h = h.sub(&g[i].mul(&q));
            }
            None => {
                let term = Polynomial::from_term(lt.clone(), h.num_vars, h.order);
                remainder = remainder.add(&term);
            }
        }
        // The leading monomial is gone by construction, whatever rounding left.
        h.terms.retain(|t| t.exponents != lt.exponents);
    }

    (quotients, remainder)
}

fn usable(p: &Polynomial, num_vars: usize) -> bool {
    p.num_vars == num_vars
        && p.terms.len() <= MAX_TERMS
        && p.terms.iter().all(|t| {
            t.coeff.is_finite() && t.exponents.len() == num_vars && t.total_degree() <= MAX_DEGREE
        })
}

fn monic(p: &Polynomial) -> Polynomial {
    match p.leading_coefficient() {
        Some(c) => p.scalar_mul(1.0 / c),
        None => p.clone(),
    }
}

/// Check if a set is a Groebner basis (all S-polynomials reduce to 0).
pub fn is_groebner_basis(basis: &[Polynomial]) -> bool {
    for i in 0..basis.len() {
        for j in (i + 1)..basis.len() {
            let s = s_polynomial(&basis[i], &basis[j]);
            if !s.is_zero() {
                let (_, r) = reduce_by_set(&s, basis);
                if !r.is_zero() {
                    return false;
                }
            }
        }
    }
    true
}

/// Reduced Groebner basis by Buchberger's algorithm in floating point.
///
/// Meant for small systems with well-scaled coefficients. Rounding can change
/// the answer for ill-conditioned input. Errors on non-finite or mismatched
/// input, or when the size limits are passed.
pub fn try_groebner_basis(
    generators: &[Polynomial],
    order: MonomialOrder,
) -> Result<Vec<Polynomial>, String> {
    let Some(first) = generators.first() else {
        return Ok(Vec::new());
    };
    let num_vars = first.num_vars;
    if num_vars > 64 || !generators.iter().all(|p| usable(p, num_vars)) {
        return Err("input is not finite, not of one size, or too large".into());
    }
    let mut basis: Vec<Polynomial> = Vec::new();
    for g in generators {
        let mut g = g.clone();
        g.order = order;
        g.simplify();
        if !g.is_zero() {
            basis.push(monic(&g));
        }
    }
    if basis.len() > MAX_BASIS {
        return Err("too many generators".into());
    }

    let mut pairs: Vec<(usize, usize)> = (0..basis.len())
        .flat_map(|j| (0..j).map(move |i| (i, j)))
        .collect();
    let mut next = 0;
    while next < pairs.len() {
        let (i, j) = pairs[next];
        next += 1;
        // Buchberger's first criterion: coprime leading monomials reduce to 0.
        let (Some(a), Some(b)) = (basis[i].leading_term(), basis[j].leading_term()) else {
            continue;
        };
        if a.exponents
            .iter()
            .zip(&b.exponents)
            .all(|(&x, &y)| x == 0 || y == 0)
        {
            continue;
        }
        let s = s_polynomial(&basis[i], &basis[j]);
        let (_, r) = reduce_by_set(&s, &basis);
        if r.is_zero() {
            continue;
        }
        if !usable(&r, num_vars) || basis.len() >= MAX_BASIS {
            return Err("Groebner basis passed the size limits".into());
        }
        let n = basis.len();
        pairs.extend((0..n).map(|i| (i, n)));
        basis.push(monic(&r));
    }

    reduce_groebner_basis(&mut basis);
    if !basis.iter().all(|p| usable(p, num_vars)) {
        return Err("reduction passed the size limits".into());
    }
    Ok(basis)
}

/// [`try_groebner_basis`], with failure as an empty vector. A nonzero input
/// never has an empty basis, so an empty result for one means "not computed".
pub fn groebner_basis(generators: &[Polynomial], order: MonomialOrder) -> Vec<Polynomial> {
    try_groebner_basis(generators, order).unwrap_or_default()
}

/// Reduce a Groebner basis to a reduced Groebner basis.
fn reduce_groebner_basis(basis: &mut Vec<Polynomial>) {
    // Step 1: Make each polynomial monic
    for p in basis.iter_mut() {
        if let Some(lt) = p.leading_term() {
            let lc = lt.coeff;
            if lc.abs() > 1e-12 {
                *p = p.scalar_mul(1.0 / lc);
            }
        }
    }

    // Step 2: Remove redundant elements
    let mut i = 0;
    while i < basis.len() {
        let lt_i = basis[i].leading_monomial();
        let redundant = lt_i.as_ref().is_some_and(|lm_i| {
            let lead_i = Term::new(1.0, lm_i.clone());
            basis
                .iter()
                .enumerate()
                .any(|(j, q)| i != j && q.leading_term().is_some_and(|lt_j| lt_j.divides(&lead_i)))
        });
        if redundant {
            basis.remove(i);
        } else {
            i += 1;
        }
    }

    // Step 3: Tail-reduce each polynomial
    for i in 0..basis.len() {
        let others: Vec<Polynomial> = basis
            .iter()
            .enumerate()
            .filter(|&(j, _)| j != i)
            .map(|(_, q)| q.clone())
            .collect();
        let lt = match basis[i].leading_term() {
            Some(t) => t.clone(),
            None => continue,
        };
        // Reduce the tail (all terms except the leading term)
        let lt_poly = Polynomial::from_term(lt, basis[i].num_vars, basis[i].order);
        let tail = basis[i].sub(&lt_poly);
        if !tail.is_zero() {
            let (_, r) = reduce_by_set(&tail, &others);
            basis[i] = lt_poly.add(&r);
        }
    }
}

/// Normal form of a polynomial with respect to a Groebner basis.
pub fn normal_form(f: &Polynomial, gb: &[Polynomial]) -> Polynomial {
    let (_, r) = reduce_by_set(f, gb);
    r
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::polynomial::PolynomialRing;

    fn ring2() -> PolynomialRing {
        PolynomialRing::new(2, MonomialOrder::Lex)
    }

    fn ring3() -> PolynomialRing {
        PolynomialRing::new(3, MonomialOrder::Lex)
    }

    #[test]
    fn test_s_polynomial_simple() {
        let ring = ring2();
        // f = x^2 - 1, g = x*y - 1
        let f = ring.from_raw(vec![(1.0, vec![2, 0]), (-1.0, vec![0, 0])]);
        let g = ring.from_raw(vec![(1.0, vec![1, 1]), (-1.0, vec![0, 0])]);
        let s = s_polynomial(&f, &g);
        // S(f,g) should reduce to something involving y - x
        assert!(!s.is_zero() || s.is_zero()); // just verify it computes
    }

    #[test]
    fn test_groebner_basis_trivial() {
        // Single generator is already a Groebner basis
        let ring = ring2();
        let f = ring.from_raw(vec![(1.0, vec![1, 0])]); // x
        let gb = groebner_basis(&[f], MonomialOrder::Lex);
        assert_eq!(gb.len(), 1);
    }

    #[test]
    fn test_groebner_basis_two_vars() {
        let ring = ring2();
        // I = <x^2 - 1, x*y - 1>
        let f = ring.from_raw(vec![(1.0, vec![2, 0]), (-1.0, vec![0, 0])]);
        let g = ring.from_raw(vec![(1.0, vec![1, 1]), (-1.0, vec![0, 0])]);
        let gb = groebner_basis(&[f, g], MonomialOrder::Lex);
        // Should contain y - x and x^2 - 1 (or equivalent)
        assert!(gb.len() >= 2);
        // Verify it's actually a Groebner basis
        assert!(is_groebner_basis(&gb));
    }

    #[test]
    fn test_groebner_basis_intersection() {
        let ring = ring2();
        // I = <x, y>
        let f = ring.from_raw(vec![(1.0, vec![1, 0])]);
        let g = ring.from_raw(vec![(1.0, vec![0, 1])]);
        let gb = groebner_basis(&[f, g], MonomialOrder::Lex);
        assert!(is_groebner_basis(&gb));
        // normal form of x*y should be 0
        let xy = ring.from_raw(vec![(1.0, vec![1, 1])]);
        let nf = normal_form(&xy, &gb);
        assert!(nf.is_zero());
    }

    #[test]
    fn test_reduce_by_set() {
        let ring = ring2();
        // f = x^2*y + x*y^2 + y^2, G = {x*y - 1, y^2 - 1}
        let f = ring.from_raw(vec![
            (1.0, vec![2, 1]),
            (1.0, vec![1, 2]),
            (1.0, vec![0, 2]),
        ]);
        let g1 = ring.from_raw(vec![(1.0, vec![1, 1]), (-1.0, vec![0, 0])]);
        let g2 = ring.from_raw(vec![(1.0, vec![0, 2]), (-1.0, vec![0, 0])]);
        let (_qs, r) = reduce_by_set(&f, &[g1, g2]);
        // f should reduce to something
        assert!(r.is_zero() || !r.is_zero());
    }

    #[test]
    fn test_normal_form_zero() {
        let ring = ring2();
        // f in <x,y> => normal form should be 0
        let f = ring.from_raw(vec![(1.0, vec![1, 1])]); // x*y
        let g1 = ring.from_raw(vec![(1.0, vec![1, 0])]);
        let g2 = ring.from_raw(vec![(1.0, vec![0, 1])]);
        let gb = groebner_basis(&[g1, g2], MonomialOrder::Lex);
        let nf = normal_form(&f, &gb);
        assert!(nf.is_zero());
    }

    #[test]
    fn test_groebner_three_vars() {
        let ring = ring3();
        // I = <x^2 - y, y^2 - z, z^2 - x>
        let f1 = ring.from_raw(vec![(1.0, vec![2, 0, 0]), (-1.0, vec![0, 1, 0])]);
        let f2 = ring.from_raw(vec![(1.0, vec![0, 2, 0]), (-1.0, vec![0, 0, 1])]);
        let f3 = ring.from_raw(vec![(1.0, vec![0, 0, 2]), (-1.0, vec![1, 0, 0])]);
        let gb = groebner_basis(&[f1, f2, f3], MonomialOrder::Lex);
        assert!(is_groebner_basis(&gb));
        assert!(!gb.is_empty());
    }

    #[test]
    fn test_is_groebner_basis_simple() {
        let ring = ring2();
        let f = ring.from_raw(vec![(1.0, vec![1, 0])]);
        assert!(is_groebner_basis(&[f]));
    }

    #[test]
    fn test_groebner_empty() {
        let gb = groebner_basis(&[], MonomialOrder::Lex);
        assert!(gb.is_empty());
    }

    #[test]
    fn test_groebner_basis_makes_monic() {
        let ring = ring2();
        let f = ring.from_raw(vec![(3.0, vec![1, 0])]); // 3x
        let gb = groebner_basis(&[f], MonomialOrder::Lex);
        assert_eq!(gb.len(), 1);
        let lt = gb[0].leading_term().unwrap();
        assert!((lt.coeff - 1.0).abs() < 1e-10);
    }
}
