//! Computational algebraic geometry in `f64`: multivariate polynomials,
//! monomial orders, ideals, reduced Groebner bases (Buchberger), elimination,
//! real solving of zero-dimensional systems, varieties, and Bezout's bound.
//!
//! The README is included below as the crate documentation; its examples
//! run as doctests.
#![warn(missing_docs)]
#![doc = include_str!("../README.md")]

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
