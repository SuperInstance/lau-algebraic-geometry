//! Invariants stated in the README, plus regression pins for documentation
//! errors corrected in 0.2.2. Each test names the claim it pins.

use lau_algebraic_geometry::agent_constraints::*;
use lau_algebraic_geometry::bezout::{find_intersections, verify_bezout};
use lau_algebraic_geometry::elimination::try_solve_elimination;
use lau_algebraic_geometry::groebner::{is_groebner_basis, normal_form};
use lau_algebraic_geometry::polynomial::Term;
use lau_algebraic_geometry::*;

fn ring2() -> PolynomialRing {
    PolynomialRing::new(2, MonomialOrder::Lex)
}

/// Correction: the README said `Term::quotient(&other)` computes
/// `self / other`. It computes `other / self` (self is the divisor).
#[test]
fn term_quotient_is_other_over_self() {
    let x = Term::new(2.0, vec![1, 0]);
    let x2y = Term::new(6.0, vec![2, 1]);
    let q = x.quotient(&x2y);
    assert_eq!(q.exponents, vec![1, 1]);
    assert_eq!(q.coeff, 3.0);
}

/// Worked example: lex reduced basis of <x^2 - 1, xy - 1> is {x - y, y^2 - 1}.
#[test]
fn worked_groebner_basis() {
    let r = ring2();
    let f = r.from_raw(vec![(1.0, vec![2, 0]), (-1.0, vec![0, 0])]);
    let g = r.from_raw(vec![(1.0, vec![1, 1]), (-1.0, vec![0, 0])]);
    let gb = try_groebner_basis(&[f, g], MonomialOrder::Lex).unwrap();
    assert_eq!(gb.len(), 2);
    assert!(is_groebner_basis(&gb));
    let x_minus_y = r.from_raw(vec![(1.0, vec![1, 0]), (-1.0, vec![0, 1])]);
    let y2_minus_1 = r.from_raw(vec![(1.0, vec![0, 2]), (-1.0, vec![0, 0])]);
    for want in [x_minus_y, y2_minus_1] {
        assert!(gb.iter().any(|p| p.sub(&want).is_zero()), "{want}");
    }
    // Normal form of x^2 is 1 (x -> y, y^2 -> 1).
    let x2 = r.from_raw(vec![(1.0, vec![2, 0])]);
    let nf = normal_form(&x2, &gb);
    assert!(nf.sub(&r.constant(1.0)).is_zero());
}

/// Correction: `consistent` means "a real solution was found", not the
/// Nullstellensatz test "1 is not in the basis". x^2 + 1 has complex
/// zeros (basis is {x^2 + 1}, not {1}) and no real ones.
#[test]
fn consistent_means_real_solution_found() {
    let mut sys = AgentConstraintSystem::new(1, vec!["x".into()]);
    let p = sys.ring.from_raw(vec![(1.0, vec![2]), (1.0, vec![0])]);
    sys.add_equality("x^2 + 1 = 0", p);
    let s = solve_agent_constraints(&sys);
    assert!(!s.consistent);
    assert!(s.complete);
    assert!(s.solutions.is_empty());
    assert_eq!(s.groebner_basis.len(), 1);
    assert_eq!(s.groebner_basis[0].total_degree(), 2);
}

/// Worked example: x + y = 10, x - y = 2 has the single solution (6, 4).
#[test]
fn worked_linear_system() {
    let mut sys = AgentConstraintSystem::new(2, vec!["x".into(), "y".into()]);
    let r = sys.ring.clone();
    sys.add_equality(
        "x + y = 10",
        r.from_raw(vec![
            (1.0, vec![1, 0]),
            (1.0, vec![0, 1]),
            (-10.0, vec![0, 0]),
        ]),
    );
    sys.add_equality(
        "x - y = 2",
        r.from_raw(vec![
            (1.0, vec![1, 0]),
            (-1.0, vec![0, 1]),
            (-2.0, vec![0, 0]),
        ]),
    );
    let s = solve_agent_constraints(&sys);
    assert!(s.consistent && s.complete);
    assert_eq!(s.num_solutions, 1);
    assert!((s.solutions[0][0] - 6.0).abs() < 1e-9);
    assert!((s.solutions[0][1] - 4.0).abs() < 1e-9);
}

/// Correction: `add_resource_constraint` / `ResourceBound` were documented
/// as `sum <= limit`. They are equations `sum = limit`.
#[test]
fn resource_constraint_is_an_equation() {
    let mut sys = AgentConstraintSystem::new(2, vec!["a".into(), "b".into()]);
    sys.add_resource_constraint(&[1.0, 1.0], 10.0, "a + b = 10");
    assert!(sys.satisfies(&[4.0, 6.0], 1e-9));
    assert!(!sys.satisfies(&[1.0, 1.0], 1e-9)); // 2 <= 10, still rejected
                                                // Too many coefficients: the constraint becomes NaN and nothing satisfies it.
    sys.add_resource_constraint(&[1.0, 1.0, 1.0], 3.0, "bad");
    assert!(!sys.satisfies(&[1.0, 1.0], 1e9));
}

/// Correction: `radical_contains` was documented as "just tests f in I".
/// It tests f^m in I for m = 1..=min(max_power, 64).
#[test]
fn radical_contains_tries_powers() {
    let r = ring2();
    let x = r.variable(0);
    let ideal = Ideal::new(vec![x.mul(&x).mul(&x)], r.clone()); // <x^3>
    assert!(!ideal.contains(&x));
    assert!(!ideal.radical_contains(&x, 2));
    assert!(ideal.radical_contains(&x, 3));
    assert!(!ideal.radical_contains(&x, 0));
}

/// Correction: `bezout_count` was documented as returning the product "if the
/// curves have no common component". It never checks; it always returns
/// deg f * deg g, even for f = g.
#[test]
fn bezout_count_does_not_check_common_components() {
    let r = ring2();
    let x = r.variable(0);
    let c = x.mul(&x).sub(&r.constant(1.0));
    assert_eq!(bezout_count(&c, &c), 4);
    // ... while the common-component case yields no finite intersection.
    assert!(find_intersections(&c, &c, 10.0, 0).is_empty());
}

/// Worked example: unit circle meets y = x in 2 = 2 * 1 transverse real points;
/// circles of radius 1 and 2 meet in no real point, so `verified` is false.
#[test]
fn worked_bezout() {
    let r = ring2();
    let circle = r.from_raw(vec![
        (1.0, vec![2, 0]),
        (1.0, vec![0, 2]),
        (-1.0, vec![0, 0]),
    ]);
    let diag = r.from_raw(vec![(1.0, vec![1, 0]), (-1.0, vec![0, 1])]);
    let res = verify_bezout(&circle, &diag, 2.0, 0);
    assert_eq!(res.theoretical_count, 2);
    assert!(res.verified);
    let h = std::f64::consts::FRAC_1_SQRT_2;
    for (x, y) in &res.found_intersections {
        assert!((x.abs() - h).abs() < 1e-9 && (x - y).abs() < 1e-9);
    }
    let big = r.from_raw(vec![
        (1.0, vec![2, 0]),
        (1.0, vec![0, 2]),
        (-4.0, vec![0, 0]),
    ]);
    let none = verify_bezout(&circle, &big, 5.0, 0);
    assert_eq!(none.theoretical_count, 4);
    assert!(none.found_intersections.is_empty() && !none.verified);
}

/// Monomial orders: the three orders on the degree-2 monomials in x, y.
/// Exhaustive over all 3 x 3 ordered pairs of {x^2, xy, y^2}.
#[test]
fn monomial_orders_on_degree_two() {
    let m = [[2u32, 0], [1, 1], [0, 2]];
    for order in [
        MonomialOrder::Lex,
        MonomialOrder::GrLex,
        MonomialOrder::GrRevLex,
    ] {
        for i in 0..3 {
            for j in 0..3 {
                // In two variables all three orders agree: x^2 > xy > y^2.
                assert_eq!(order.compare(&m[i], &m[j]), j.cmp(&i));
            }
        }
    }
    // They differ in three variables: xz^0... grlex vs grevlex on y^2 vs xz.
    let (y2, xz) = ([0u32, 2, 0], [1u32, 0, 1]);
    assert_eq!(
        MonomialOrder::GrLex.compare(&xz, &y2),
        std::cmp::Ordering::Greater
    );
    assert_eq!(
        MonomialOrder::GrRevLex.compare(&xz, &y2),
        std::cmp::Ordering::Less
    );
}

/// Error variants of the solvers, by triggering input.
#[test]
fn error_variants() {
    let r = ring2();
    let x = r.variable(0);
    let y = r.variable(1);
    assert!(try_solve_elimination(&[], 2).is_err());
    assert!(try_solve_elimination(&[x.sub(&y)], 2).is_err()); // a line: infinitely many
    let nan = r.constant(f64::NAN);
    assert!(try_groebner_basis(&[nan], MonomialOrder::Lex).is_err());
    assert!(groebner_basis(&[r.variable(5)], MonomialOrder::Lex).is_empty());
    // 1 in the ideal: Ok(empty), no solutions at all.
    let one = r.constant(1.0);
    assert_eq!(try_solve_elimination(&[one, x], 2).unwrap().len(), 0);
}

/// Dimension over C from leading monomials.
#[test]
fn dimensions() {
    let r = ring2();
    let x = r.variable(0);
    let y = r.variable(1);
    let dim = |eqs: Vec<Polynomial>| AffineVariety::new(eqs, r.clone()).dimension();
    assert_eq!(dim(vec![x.mul(&y)]), Some(1));
    assert_eq!(dim(vec![x.clone(), y.clone()]), Some(0));
    assert_eq!(dim(vec![]), Some(2));
    assert_eq!(dim(vec![r.constant(1.0)]), None);
    // x^2 + 1 has dimension 0 over C despite having no real points.
    let r1 = PolynomialRing::new(1, MonomialOrder::Lex);
    let v = AffineVariety::new(vec![r1.from_raw(vec![(1.0, vec![2]), (1.0, vec![0])])], r1);
    assert_eq!(v.dimension(), Some(0));
}
