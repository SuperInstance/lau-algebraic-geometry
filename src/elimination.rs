//! Elimination theory: elimination ideals, extension theorem.

use crate::groebner::try_groebner_basis;
use crate::monomial_order::MonomialOrder;
use crate::polynomial::Polynomial;

const MAX_SOLUTIONS: usize = 1024;

/// Lex Groebner basis of the `l`-th elimination ideal (without the first `l`
/// variables). If it cannot be computed, the single element is a NaN constant.
pub fn elimination_ideal(generators: &[Polynomial], l: usize) -> Vec<Polynomial> {
    let Some(first) = generators.first() else {
        return vec![];
    };
    let num_vars = first.num_vars;
    if l >= num_vars {
        return vec![];
    }
    match try_groebner_basis(generators, MonomialOrder::Lex) {
        Ok(gb) => gb
            .into_iter()
            .filter(|p| {
                p.terms
                    .iter()
                    .all(|t| t.exponents[..l].iter().all(|&e| e == 0))
            })
            .collect(),
        Err(_) => vec![Polynomial::constant(f64::NAN, num_vars, MonomialOrder::Lex)],
    }
}

/// Whether `partial_point` (the variables after the first `l`) lies on the
/// variety of the elimination ideal. Needed for it to extend to a solution,
/// but not enough: see the Extension Theorem.
pub fn can_extend(generators: &[Polynomial], l: usize, partial_point: &[f64]) -> bool {
    let Some(first) = generators.first() else {
        return true;
    };
    let num_vars = first.num_vars;
    if l >= num_vars || partial_point.len() != num_vars - l {
        return false;
    }
    let mut full = vec![0.0; num_vars];
    full[l..].copy_from_slice(partial_point);
    elimination_ideal(generators, l)
        .iter()
        .all(|p| p.evaluate(&full).abs() < 1e-8)
}

fn value(c: &[f64], x: f64) -> (f64, f64) {
    // p(x) and the size of its terms, for a relative zero test.
    c.iter()
        .rev()
        .fold((0.0, 0.0), |(v, s), &a| (v * x + a, s * x.abs() + a.abs()))
}

/// All real roots of `c[0] + c[1] x + ...`, separated by the roots of the
/// derivative.
fn real_roots(c: &[f64]) -> Vec<f64> {
    // Only true zeros go: a leading 1 beside a constant of 1e15 is real.
    let mut c = c.to_vec();
    while c.last().is_some_and(|&a| a == 0.0) {
        c.pop();
    }
    match c.len() {
        0 | 1 => return vec![],
        2 => return vec![-c[0] / c[1]],
        _ => {}
    }
    let lead = c[c.len() - 1];
    let bound = 1.0 + c.iter().fold(0.0f64, |m, a| m.max((a / lead).abs()));
    let derivative: Vec<f64> = (1..c.len()).map(|i| i as f64 * c[i]).collect();
    let critical = real_roots(&derivative);
    let mut ends = vec![-bound];
    ends.extend(critical.iter().copied().filter(|x| x.abs() < bound));
    ends.push(bound);

    let mut roots = Vec::new();
    for w in ends.windows(2) {
        let (mut a, mut b) = (w[0], w[1]);
        let sign = value(&c, a).0;
        if sign * value(&c, b).0 < 0.0 {
            for _ in 0..200 {
                let mid = 0.5 * (a + b);
                if value(&c, mid).0 * sign > 0.0 {
                    a = mid;
                } else {
                    b = mid;
                }
            }
            roots.push(0.5 * (a + b));
        }
    }
    // Roots of even multiplicity touch zero at a critical point.
    for &x in &critical {
        let (v, size) = value(&c, x);
        if v.abs() <= 1e-9 * size {
            roots.push(x);
        }
    }
    roots.sort_by(f64::total_cmp);
    roots.dedup_by(|a, b| (*a - *b).abs() <= 1e-6 * (1.0 + b.abs()));
    roots
}

fn satisfied(p: &Polynomial, point: &[f64]) -> bool {
    let size: f64 = p
        .terms
        .iter()
        .map(|t| {
            let mut one = p.clone();
            one.terms = vec![t.clone()];
            one.evaluate(point).abs()
        })
        .sum();
    p.evaluate(point).abs() <= 1e-6 * size.max(1e-6)
}

/// All real solutions of a system with finitely many complex solutions, by a
/// Lex basis and back-substitution. Errors when the solutions are not finitely
/// many, when the basis cannot be computed, or past the limits. Clustered or
/// ill-conditioned roots can be missed.
pub fn try_solve_elimination(
    generators: &[Polynomial],
    num_vars: usize,
) -> Result<Vec<Vec<f64>>, String> {
    if generators.is_empty() || num_vars == 0 || generators[0].num_vars != num_vars {
        return Err("need equations in num_vars variables".into());
    }
    let gb = try_groebner_basis(generators, MonomialOrder::Lex)?;
    let leads: Vec<Vec<u32>> = gb.iter().filter_map(|p| p.leading_monomial()).collect();
    if leads.iter().any(|m| m.iter().all(|&e| e == 0)) {
        return Ok(vec![]); // the basis holds 1: no solutions at all
    }
    let pure = |v: usize| {
        leads
            .iter()
            .any(|m| m[v] > 0 && m.iter().enumerate().all(|(i, &e)| i == v || e == 0))
    };
    if !(0..num_vars).all(pure) {
        return Err("not finitely many solutions".into());
    }

    let mut partial = vec![vec![0.0f64; num_vars]];
    for var in (0..num_vars).rev() {
        // Basis elements in this variable and later ones only.
        let here: Vec<&Polynomial> = gb
            .iter()
            .filter(|p| {
                p.terms
                    .iter()
                    .all(|t| t.exponents[..var].iter().all(|&e| e == 0))
                    && p.terms.iter().any(|t| t.exponents[var] > 0)
            })
            .collect();
        let mut extended = Vec::new();
        for point in &partial {
            // Substitute the known values: one polynomial in `var` each.
            let univariate: Vec<Vec<f64>> = here
                .iter()
                .map(|p| {
                    let degree = p.terms.iter().map(|t| t.exponents[var]).max().unwrap_or(0);
                    let mut c = vec![0.0; degree as usize + 1];
                    let mut size = vec![0.0; degree as usize + 1];
                    for t in &p.terms {
                        let mut v: f64 = t.coeff;
                        for (x, &e) in point.iter().zip(&t.exponents).skip(var + 1) {
                            v *= x.powi(e as i32);
                        }
                        c[t.exponents[var] as usize] += v;
                        size[t.exponents[var] as usize] += v.abs();
                    }
                    for (c, size) in c.iter_mut().zip(size) {
                        if c.abs() <= 1e-7 * size {
                            *c = 0.0;
                        }
                    }
                    c
                })
                .collect();
            // The lowest degree that did not vanish gives the candidates.
            // Candidates come from every polynomial, not only the lowest one:
            // a coefficient that should be zero may be left with rounding
            // noise, and its root would then hide the real ones.
            let degrees = univariate
                .iter()
                .map(|c| (c, c.iter().rposition(|&a| a != 0.0)))
                .filter(|(_, d)| d.is_some());
            if degrees.clone().next().is_none() {
                return Err("lost precision during back-substitution".into());
            }
            if degrees.clone().any(|(_, d)| d > Some(64)) {
                return Err("degree above 64".into());
            }
            let mut roots: Vec<f64> = degrees.flat_map(|(c, _)| real_roots(c)).collect();
            roots.sort_by(f64::total_cmp);
            roots.retain(|&root| {
                let mut next = point.clone();
                next[var] = root;
                here.iter().all(|p| satisfied(p, &next))
            });
            roots.dedup_by(|a, b| (*a - *b).abs() <= 1e-6 * (1.0 + b.abs()));
            for root in roots {
                let mut next = point.clone();
                next[var] = root;
                extended.push(next);
            }
        }
        if extended.len() > MAX_SOLUTIONS {
            return Err("too many solutions".into());
        }
        partial = extended;
    }
    partial.retain(|p| generators.iter().all(|g| satisfied(g, p)));
    Ok(partial)
}

/// [`try_solve_elimination`], with every failure as an empty list.
pub fn solve_elimination(generators: &[Polynomial], num_vars: usize) -> Vec<Vec<f64>> {
    try_solve_elimination(generators, num_vars).unwrap_or_default()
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
    fn test_elimination_ideal_basic() {
        let ring = ring2();
        // <x+y, x-y> with lex order: first elimination ideal should give y
        let f1 = ring.from_raw(vec![(1.0, vec![1, 0]), (1.0, vec![0, 1])]);
        let f2 = ring.from_raw(vec![(1.0, vec![1, 0]), (-1.0, vec![0, 1])]);
        let elim = elimination_ideal(&[f1, f2], 1);
        // Should give polynomial in y only
        assert!(!elim.is_empty());
        for p in &elim {
            assert!(p.terms.iter().all(|t| t.exponents[0] == 0));
        }
    }

    #[test]
    fn test_elimination_trivial() {
        let elim = elimination_ideal(&[], 1);
        assert!(elim.is_empty());
    }

    #[test]
    fn test_elimination_three_vars() {
        let ring = ring3();
        // <x + y + z, y + z>
        let f1 = ring.from_raw(vec![
            (1.0, vec![1, 0, 0]),
            (1.0, vec![0, 1, 0]),
            (1.0, vec![0, 0, 1]),
        ]);
        let f2 = ring.from_raw(vec![(1.0, vec![0, 1, 0]), (1.0, vec![0, 0, 1])]);
        let elim = elimination_ideal(&[f1, f2], 1);
        // After eliminating x, should have something in y, z
        for p in &elim {
            assert!(p.terms.iter().all(|t| t.exponents[0] == 0));
        }
    }

    #[test]
    fn test_solve_simple_system() {
        let ring = ring2();
        // x + y = 0, x - y = 0 => x = 0, y = 0
        let f1 = ring.from_raw(vec![(1.0, vec![1, 0]), (1.0, vec![0, 1])]);
        let f2 = ring.from_raw(vec![(1.0, vec![1, 0]), (-1.0, vec![0, 1])]);
        let sols = solve_elimination(&[f1, f2], 2);
        assert!(!sols.is_empty());
        for sol in &sols {
            assert!(sol[0].abs() < 0.1);
            assert!(sol[1].abs() < 0.1);
        }
    }

    #[test]
    fn test_can_extend() {
        let ring = ring2();
        let f1 = ring.from_raw(vec![(1.0, vec![1, 0]), (1.0, vec![0, 1])]); // x + y
        let f2 = ring.from_raw(vec![(1.0, vec![1, 0]), (-1.0, vec![0, 1])]); // x - y
                                                                             // x=0, y=0 can extend
        assert!(can_extend(&[f1, f2], 1, &[0.0]));
    }
}
