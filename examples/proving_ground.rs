//! Proving-ground harness for `lau-algebraic-geometry`: runs the README quick-start workload
//! 20 times, asserting its checks every iteration, and prints a deterministic
//! iteration count plus measured wall time. Same count on every machine;
//! elapsed time is the measured part. See docs/THOR-PROVING-GROUND.md.
#![allow(unused_variables, unused_mut)]

use lau_algebraic_geometry::*;

fn main() {
    let iterations: u64 = 20;
    let start = std::time::Instant::now();
    let mut count_checksum: u64 = 0;
    for i in 0..iterations {
        count_checksum += i + 1;
        let ring = PolynomialRing::new(2, MonomialOrder::Lex);

        // x² - 1
        let p = ring.from_raw(vec![
            (1.0, vec![2, 0]),  // x²
            (-1.0, vec![0, 0]), // -1
        ]);

        // Evaluate at x=1, y=anything
        assert!(p.vanishes_at(&[1.0, 0.0], 1e-10)); // 1² - 1 = 0
        assert!(!p.vanishes_at(&[2.0, 0.0], 1e-10)); // 2² - 1 ≠ 0
    }
    let elapsed_ms = start.elapsed().as_secs_f64() * 1000.0;
    println!(
        "proving_ground crate=lau-algebraic-geometry iterations={iterations} count_checksum={count_checksum} elapsed_ms={elapsed_ms:.3}"
    );
}
