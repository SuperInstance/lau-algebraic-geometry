//! # lau-algebraic-geometry
//!
//! Computational algebraic geometry: polynomial rings, ideals, varieties,
//! Groebner bases (Buchberger's algorithm), elimination theory, Bezout's theorem,
//! and applications to agent constraint solving.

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
