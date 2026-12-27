//! # lau-algebraic-geometry
//!
//! Computational algebraic geometry: polynomial rings, ideals, varieties,
//! Groebner bases (Buchberger's algorithm), elimination theory, Bezout's theorem,
//! and applications to agent constraint solving.
//!
//! # Example
//!
//! ```
//! //! Basic example for `lau-algebraic-geometry`, from the README quick-start (verified as a doctest where the crate includes it).
//! #![allow(unused_variables, unused_mut)]
//!
//! use lau_algebraic_geometry::*;
//!
//! fn main() {
//!     let ring = PolynomialRing::new(2, MonomialOrder::Lex);
//!
//!     // x² - 1
//!     let p = ring.from_raw(vec![
//!         (1.0, vec![2, 0]),  // x²
//!         (-1.0, vec![0, 0]), // -1
//!     ]);
//!
//!     // Evaluate at x=1, y=anything
//!     assert!(p.vanishes_at(&[1.0, 0.0], 1e-10)); // 1² - 1 = 0
//!     assert!(!p.vanishes_at(&[2.0, 0.0], 1e-10)); // 2² - 1 ≠ 0
//!     println!("lau-algebraic-geometry basic example ok");
//! }
//! ```
//!

pub mod agent_constraints;
pub mod bezout;
pub mod elimination;
pub mod groebner;
pub mod ideal;
pub mod monomial_order;
pub mod polynomial;
pub mod variety;

pub use agent_constraints::solve_agent_constraints;
pub use bezout::bezout_count;
pub use elimination::elimination_ideal;
pub use groebner::{groebner_basis, try_groebner_basis};
pub use ideal::Ideal;
pub use monomial_order::MonomialOrder;
pub use polynomial::{Polynomial, PolynomialRing};
pub use variety::{AffineVariety, ProjectiveVariety};

#[doc = include_str!("../README.md")]
#[cfg(doctest)]
pub struct ReadmeDoctests;
