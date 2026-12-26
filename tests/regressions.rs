use lau_algebraic_geometry::agent_constraints::resource_allocation;
use lau_algebraic_geometry::bezout::find_intersections;
use lau_algebraic_geometry::elimination::{solve_elimination, try_solve_elimination};
use lau_algebraic_geometry::variety::vanishing_ideal;
use lau_algebraic_geometry::*;

/// Small fixed-seed generator: integers in [-n, n].
struct Rng(u64);
impl Rng {
    fn int(&mut self, n: i64) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (((self.0 >> 33) % (2 * n as u64 + 1)) as i64 - n) as f64
    }
}

fn ring() -> PolynomialRing {
    PolynomialRing::new(2, MonomialOrder::Lex)
}

/// (x - a)(x - b) and y - x - c: solutions known by construction.
#[test]
fn solver_finds_every_root() {
    let r = ring();
    let (x, y) = (r.variable(0), r.variable(1));
    let mut rng = Rng(1);
    for _ in 0..60 {
        let (a, b, c) = (rng.int(20), rng.int(20), rng.int(5));
        let f = x.sub(&r.constant(a)).mul(&x.sub(&r.constant(b)));
        let g = y.sub(&x).sub(&r.constant(c));
        let mut got = solve_elimination(&[f, g], 2);
        got.sort_by(|p, q| p[0].total_cmp(&q[0]));
        let mut want = vec![a.min(b), a.max(b)];
        want.dedup();
        assert_eq!(got.len(), want.len(), "{a} {b} {c}");
        for (p, w) in got.iter().zip(want) {
            assert!((p[0] - w).abs() < 1e-6 && (p[1] - w - c).abs() < 1e-6);
        }
    }
    let one = r.constant(1.0);
    assert_eq!(
        solve_elimination(&[x.mul(&x).sub(&one), y.sub(&one)], 2).len(),
        2
    );
    assert!(try_solve_elimination(&[x.sub(&y)], 2).is_err());
}

#[test]
fn intersection_vanishing_ideal_and_dimension() {
    let r = ring();
    let (x, y) = (r.variable(0), r.variable(1));
    let c = |v| r.constant(v);
    let i = Ideal::new(vec![x.sub(&c(1.0))], r.clone());
    let j = Ideal::new(vec![x.sub(&c(2.0))], r.clone());
    let both = i.intersection(&j);
    assert!(both.contains(&x.sub(&c(1.0)).mul(&x.sub(&c(2.0)))));
    assert!(!both.contains(&x.sub(&c(1.0))));

    let v = vanishing_ideal(&[vec![0.0, 0.0], vec![1.0, 1.0]], &r);
    let on = |p: &[f64]| v.generators.iter().all(|g| g.evaluate(p).abs() < 1e-9);
    assert!(on(&[0.0, 0.0]) && on(&[1.0, 1.0]) && !on(&[0.0, 1.0]) && !on(&[1.0, 0.0]));

    let dim = |eqs: Vec<Polynomial>| AffineVariety::new(eqs, r.clone()).dimension();
    assert_eq!(dim(vec![x.clone(), x.clone()]), Some(1));
    assert_eq!(dim(vec![x.mul(&y)]), Some(1));
    assert_eq!(dim(vec![x.clone(), y.clone()]), Some(0));
    assert_eq!(dim(vec![c(1.0)]), None);
    let square = AffineVariety::new(vec![x.mul(&x)], r.clone());
    assert!(square.is_contained_in(&AffineVariety::new(vec![x.clone()], r.clone())));
}

#[test]
fn off_grid_points_and_resources() {
    let r = ring();
    let f = r.variable(0).sub(&r.constant(0.33));
    let g = r.variable(1).sub(&r.constant(0.33));
    let pts = find_intersections(&f, &g, 5.0, 10);
    assert_eq!(pts.len(), 1);
    assert!((pts[0].0 - 0.33).abs() < 1e-9);

    // Minimums are inequalities: a slice, not finitely many points.
    let s = solve_agent_constraints(&resource_allocation(2, 10.0, &[3.0, 4.0]));
    assert!(!s.complete && s.solutions.is_empty());
    assert!(s.groebner_basis.iter().any(|p| !p.is_zero()));
}

#[test]
fn hard_or_bad_input_ends() {
    let r = ring();
    let bad = r.variable(7);
    assert!(try_groebner_basis(&[bad], MonomialOrder::Lex).is_err());
    assert!(r.variable(0).evaluate(&[]).is_nan());
    let tiny = r.from_raw(vec![(1e-13, vec![1, 0])]);
    assert!(!tiny.is_zero());
    let big = r.from_raw(vec![(1.0, vec![u32::MAX, 0]), (1.0, vec![0, 1])]);
    assert!(try_groebner_basis(&[big.clone(), big], MonomialOrder::Lex).is_err());
}

#[test]
fn many_points_give_a_vanishing_ideal_or_a_nan_never_a_wrong_one() {
    let mut rng = Rng(11);
    let mut answered = 0;
    for _ in 0..40 {
        let mut points: Vec<Vec<f64>> = Vec::new();
        while points.len() < 9 {
            let p = vec![rng.int(5), rng.int(5)];
            if !points.contains(&p) {
                points.push(p);
            }
        }
        let ideal = vanishing_ideal(&points, &ring());
        if ideal
            .generators
            .iter()
            .any(|g| g.evaluate(&[0.0, 0.0]).is_nan())
        {
            continue;
        }
        answered += 1;
        for g in &ideal.generators {
            for p in &points {
                let size: f64 = g
                    .terms
                    .iter()
                    .map(|t| {
                        (t.coeff
                            * p[0].powi(t.exponents[0] as i32)
                            * p[1].powi(t.exponents[1] as i32))
                        .abs()
                    })
                    .sum();
                assert!(g.evaluate(p).abs() <= 1e-6 * size.max(1.0), "{points:?}");
            }
        }
    }
    assert!(answered > 0);
}

#[test]
fn a_noisy_zero_does_not_hide_solutions() {
    for scale in [1.0, 1000.0] {
        let points = [[-1.0, -5.0, 0.0], [3.0, 0.0, 0.0], [3.0, -3.0, 3.0]]
            .map(|p| p.map(|x| x / scale).to_vec());
        let r = PolynomialRing::new(3, MonomialOrder::Lex);
        let ideal = vanishing_ideal(&points, &r);
        let found = try_solve_elimination(&ideal.generators, 3).unwrap();
        assert_eq!(found.len(), 3, "{scale}: {found:?}");
    }
}
