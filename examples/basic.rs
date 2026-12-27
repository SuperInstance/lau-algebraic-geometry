//! Basic example for `lau-algebraic-geometry`, from the README quick-start (verified as a doctest where the crate includes it).
#![allow(unused_variables, unused_mut)]

use lau_algebraic_geometry::*;

fn main() {
    let ring = PolynomialRing::new(2, MonomialOrder::Lex);

    // x² - 1
    let p = ring.from_raw(vec![
        (1.0, vec![2, 0]),  // x²
        (-1.0, vec![0, 0]), // -1
    ]);

    // Evaluate at x=1, y=anything
    assert!(p.vanishes_at(&[1.0, 0.0], 1e-10)); // 1² - 1 = 0
    assert!(!p.vanishes_at(&[2.0, 0.0], 1e-10)); // 2² - 1 ≠ 0
    println!("lau-algebraic-geometry basic example ok");
}
